"""
Defines the shadow4 beam and associated methods and utilities.

VERY IMPORTANT: Column 11 (index 10) is wavenumber (cm^-1) as internally in Shadow.

                Photon energy in eV is now column 26 (index 25).

"""
import numpy
import scipy.constants as codata
from numpy.testing import assert_almost_equal

import h5py
import time
import os

from syned.beamline.shape import Rectangle, Ellipse, TwoEllipses, Circle
from shadow4.tools.arrayofvectors import vector_modulus, vector_dot, vector_cross, vector_norm, vector_multiply_scalar

A2EV = 2.0 * numpy.pi / (codata.h * codata.c / codata.e * 1e2)

class S4Beam(object):
    """
    Implements a beam. Internally it is an array of N rays and 18 columns.

    Parameters
    ----------
    N : int, optional
        The number of rays. Not used if array is defined.

    array : numpy array, optional
        The numpy array (N, 18) with the data.

    N_cleaned : None or int, optional
        To initialize a beam with an array that comes from a beam "cleaned from its lost rays", input here
        the total number of rays including the lost rays (it should be > array.shape[0]).

        Typically this keyword is not used (i.e. leave the default N_cleaned=None).

    See Also
    --------
    shadow4.S4Beam.column_names : columns contents.

    """
    def __init__(self, N=1000, array=None, N_cleaned=None):
        if array is not None:
            N, ncol = array.shape
            if ncol != 18:
                raise Exception ("Bad array shape: must be (npoints,18)")
            self.rays = array.copy()
        else:
            self.rays = numpy.zeros((N,18))

        self._N_cleaned = N_cleaned # this is None unless the beam has been cleaned

    @classmethod
    def initialize_from_array(cls, array):
        """
        Creates an S4Beam instance from an array.

        Parameters
        ----------
        array : numpy array
            array to initialize the S4beam.

        Returns
        -------
            an instance of S4Beam.

        """
        if array.shape[1] != 18:
            raise Exception("Bad array shape: must be (npoints,18)")
        return S4Beam(array=array)

    @classmethod
    def initialize_as_pencil(cls, N=1000):
        """
        Creates a pencil beam (point source of zero divergence).

        Parameters
        ----------
        N : int, optional
            Number of rays.

        Returns
        -------
        S4Beam instance
            A pencil beam (zero cross section, zero divergence).

        """
        beam = S4Beam(N)
        beam.set_column(5, 1.0) # Vy
        beam.set_column(7, 1.0) # Es
        beam.set_column(10, 1.0) # flag
        beam.set_column(11, 2 * numpy.pi / 1e-8) # wavenumber (1 A)
        beam.set_column(12, numpy.arange(N, dtype=float)) # index

        return beam


    def duplicate(self):
        """
        Duplicates a S4Beam instance.

        Returns
        -------
        S4Beam instance
            A copy of the S4Beam instance.

        """
        return S4Beam(array=self.rays.copy(), N_cleaned=self._N_cleaned)

    def clean_lost_rays(self):
        """
        Clean the lost rays from the beam. It removed the lost rays from the stored beam. It saves memory.
        Useful when lost rays are not longer interesting.

        Returns
        -------
        S4Beam instance
            The S4Beam without lost rays.

        """
        self._N_cleaned = self.get_number_of_rays(nolost=0)
        self.rays       = self.rays[numpy.where(self.rays[:, 9] > 0.0)]

    def append_beam(self, beam_to_append, update_column_index=True):
        """
        Appends the rays of an extra given beam.

        Parameters
        ----------
         beam_to_append: instance of S4Beam
            The beam which rays are going to be appended.
         update_column_index: bool
            If True, the indices (from the index column 12) of the appended beam are changed to concatenate the
            existing indices. If False there is no change (therefore resulting in duplicated indices).


        """
        if not isinstance(beam_to_append, S4Beam): raise Exception("beam_to_append must be an instance of S4Beam")
        array1 = self.rays
        array2 = beam_to_append.rays.copy()
        N1 = self.N
        N2 = beam_to_append.N
        if update_column_index:
            array2[:, 11] = array2[:, 11] + N1

        result = numpy.empty((array1.shape[0] + array2.shape[0], 18))
        result[:array1.shape[0]] = array1
        result[array1.shape[0]:] = array2

        self.rays = result
        if self.is_cleaned() or beam_to_append.is_cleaned():
            self._N_cleaned = N1 + N2

    def is_cleaned(self):
        """
        Tells if the lost rays of the beam have been cleaned using S4Beam.clean_lost_rays().

        Returns
        -------
        Boolean
            True if beam has been cleaned, else False.

        """

        return (False if self._N_cleaned is None else True)

    #
    # getters
    #
    def get_rays(self, nolost=0):
        """
        Returns a numpy array (N,18) with the rays.

        Parameters
        ----------
        nolost : int, optional
            * 0=return all rays,
            * 1=Return only good rays (non-lost rays),
            * 2=Return only lost rays.

        Returns
        -------
        numpy array (npoints,18)
            The rays.

        """

        if nolost == 0:
            return self.rays.copy()
        elif nolost == 1:
            f  = numpy.where(self.rays[:, 9] > 0.0)
            if len(f[0])==0:
                print ('S4Beam.get_rays: no GOOD rays, returning empty array')
                return numpy.empty(0)
            else:
                return self.rays[f[0],:].copy()
        elif nolost == 2:
            if self._N_cleaned is None:
                f  = numpy.where(self.rays[:, 9] < 0.0)
                if len(f[0]) == 0:
                    print ('S4Beam.get_rays: no BAD rays, returning empty array.')
                    return numpy.empty(0)
                else:
                    return self.rays[f[0], :].copy()
            else:
                print ('S4Beam.get_rays: Beam has been CLEANED, returning empty array.')
                return numpy.empty(0)

    @property
    def rays_good(self):
        """
        Returns a numpy array with the good rays.

        Returns
        -------
        numpy array (ngoodrays,18)
            The good rays.

        """
        return self.get_rays(nolost=1)

    @property
    def rays_bad(self):
        """
        Returns a numpy array with the bad rays.

        Returns
        -------
        numpy array (nbadrays,18)
            The bad rays.

        """
        return self.get_rays(nolost=2)

    def get_number_of_rays(self, nolost=0):
        """
        Returns the number of rays.

        Parameters
        ----------
        nolost : int, optional
            * 0=return the total number of rays,
            * 1=Return the number of good rays (non-lost rays),
            * 2=Return the number of STORED lost rays (see Notes).

        Notes
        -----
        Note: in general, when the beam "has not been cleaned" (using clean_lost_rays()) the total number of rays is
        equal to good rays plus lost rays, and all of them are stored in the beam.
        If the beam has been cleaned, get_number_of_rays(nolost=2), returns the number of the lost rays that are
        physically stored in the beam. Calling beam.get_number_of_rays(nolost=2) on a beam that has just been
        beam.clean_lost_rays() will return zero. It may not be zero if the beam is traced after cleaned and not
        re-clean.

        Returns
        -------
        int
            The number of rays.

        """
        try:
            w = self.get_column(10)
        except Exception:
            print("Error: Empty beam...")
            return 0

        if self.is_cleaned():
            if nolost == 0:
                return self._N_cleaned
            if nolost == 1:
                return numpy.array(numpy.where(w >= 0)).size
            if nolost == 2:
                return numpy.array(numpy.where(w < 0)).size
        else:
            if nolost == 0:
                return w.size
            if nolost == 1:
                return numpy.array(numpy.where(w >= 0)).size
            if nolost == 2:
                return numpy.array(numpy.where(w < 0)).size

        return self.rays.shape[0]

    def get_number_of_rays_stored(self):
        """
        Returns the number of rays stored in the beam (rays.shape[0]).

        Notes
        -----
        For a beam that has not been cleaned, it is equal to get_number_of_rays(nolost=0). For a cleaned beam (see
        clean_lost_rays()), get_number_of_rays(nolost=0) also counts the lost rays that have been removed, so arrays
        with one value per ray (e.g., reflectivities) must be dimensioned with get_number_of_rays_stored().

        Returns
        -------
        int
            The number of stored rays.

        """
        return self.rays.shape[0]

    @property
    def N(self):
        """
        Returns the total number of rays.

        Returns
        -------
        int
            The total number of rays.

        """
        return self.get_number_of_rays(nolost=0)

    @property
    def Ngood(self):
        """
        Returns the number of good rays.

        Returns
        -------
        int
            The number of good rays.

        """
        return self.get_number_of_rays(nolost=1)

    @property
    def Nbad(self):
        """
        Returns the number of STORED bad rays (see Notes in get_number_of_rays()).

        Returns
        -------
        int
            The number of bad rays.

        """
        return self.get_number_of_rays(nolost=2)

    @property
    def Nstored(self):
        """
        Returns the number of stored rays (rays.shape[0]).

        Returns
        -------
        int
            The number of stored rays.

        """
        return self.get_number_of_rays_stored()

    def get_photon_energy_eV(self, nolost=0):
        """
        Returns a numpy array with the photon energy of the rays in eV.

        Parameters
        ----------
        nolost : int, optional
            * 0=return all rays,
            * 1=Return only good rays (non-lost rays),
            * 2=Return only lost rays.

        Returns
        -------
        numpy array (npoints)
            The photon energies (in eV) of the rays.

        """
        return self.get_column(11, nolost=nolost) / A2EV

    def get_photon_wavelength(self, nolost=0):
        """
        Returns a numpy array with the photon energy of the rays in eV.

        Parameters
        ----------
        nolost : int, optional
            * 0=return all rays,
            * 1=Return only good rays (non-lost rays),
            * 2=Return only lost rays.

        Returns
        -------
        numpy array (npoints)
            The wavelengths (in m) of the rays.

        """
        return 2 * numpy.pi / self.get_column(11, nolost=nolost) * 1e-2

    def get_intensity(self, nolost=0, polarization=0):
        """
        Returns a numpy array with the intensities of the rays.

        Parameters
        ----------
        nolost : int, optional
            * 0=return all rays,
            * 1=Return only good rays (non-lost rays),
            * 2=Return only lost rays.

        polarization : int, optional
            * 0=total,
            * 1=sigma,
            * 2=pi.

        Returns
        -------
        numpy array (npoints)
            The intensities of the rays.

        """
        if polarization == 0:
            w = self.get_column(23,nolost=nolost)
        elif polarization == 1:
            w = self.get_column(24, nolost=nolost)
        elif polarization == 2:
            w = self.get_column(25, nolost=nolost)
        return w.sum()

    def get_column(self, column, nolost=0):
        """
        Returns a numpy array with the values of the rays in a given column.

        The column number can be 1:18 (stored data) or > 18 for other parameters
        calculated from the 18 stored ones.

        Parameters
        ----------
        column : int
            Number of column (starting with 1). Possible choice for column are:

            *  1   X spatial coordinate [user's unit]
            *  2   Y spatial coordinate [user's unit]
            *  3   Z spatial coordinate [user's unit]
            *  4   Xp direction or divergence [rads]
            *  5   Yp direction or divergence [rads]
            *  6   Zp direction or divergence [rads]
            *  7   X component of the electromagnetic vector (s-polariz)
            *  8   Y component of the electromagnetic vector (s-polariz)
            *  9   Z component of the electromagnetic vector (s-polariz)
            * 10   Lost ray flag
            * 11   wavenumber (2 pi / lambda[cm]) !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            * 12   Ray index
            * 13   Optical path length
            * 14   Phase (s-polarization) in rad
            * 15   Phase (p-polarization) in rad
            * 16   X component of the electromagnetic vector (p-polariz)
            * 17   Y component of the electromagnetic vector (p-polariz)
            * 18   Z component of the electromagnetic vector (p-polariz)
            *
            * 19   Wavelength [A]
            * 20   R= SQRT(X^2+Y^2+Z^2)
            * 21   angle from Y axis
            * 22   the magnitude of the Electromagnetic vector
            * 23   `|`E`|`^2 (total intensity)
            * 24   total intensity for s-polarization
            * 25   total intensity for p-polarization
            * 26   photon energy in eV !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            * 27   K = 2 pi / lambda * col4 [A^-1]
            * 28   K = 2 pi / lambda * col5 [A^-1]
            * 29   K = 2 pi / lambda * col6 [A^-1]
            * 30   S0- = `|`Es`|`^2 + `|`Ep`|`^2
            * 31   S1- = `|`Es`|`^2 - `|`Ep`|`^2
            * 32   S2- = -2 `|`Es`|` `|`Ep`|` cos(phase_s-phase_p)
            * 33   S3-stokes = 2 `|`Es`|` `|`Ep`|` sin(phase_s-phase_p)
            * 34   Power = intensity(col 23) * energy (col 26)
            * 35   Angle-X with Y: `|`arcsin(X')`|`
            * 36   Angle-Z with Y: `|`arcsin(Z')`|`
            * 37   Angle-X with Y: `|`arcsin(X' - <X'>)`|`, <X'> mean weighted with the intensity (col 23)
            * 38   Angle-Z with Y: `|`arcsin(Z' - <Z'>)`|`, <Z'> mean weighted with the intensity (col 23)
            * 39   Phase difference in rad: Phase (s-polarization) - Phase (p-polarization)
            * 40   Complex amplitude of the electric vector (s-polarization) = `|`Es`|` exp(i phase_s)
            * 41   Complex amplitude of the electric vector (p-polarization) = `|`Ep`|` exp(i phase_p)
            * 42   P1 normalized Stokes = S1/S0
            * 43   P2 normalized Stokes = S2/S0
            * 44   P3 normalized Stokes = S3/S0

        Notes
        -----
        Column 11 in Shadow3 is column 26 in Shadow4.

        The Stokes parameters (columns 30-33 and 42-44) follow the conventions of M. Sanchez del Rio et al.,
        "Producing and Measuring Circularly Polarized X-rays: A Jones and Mueller-Stokes Treatment of Crystal
        Phase Plates" (unpublished draft): S0=`|`Ex`|`^2+`|`Ey`|`^2, S1=`|`Ex`|`^2-`|`Ey`|`^2, S2=2 Re(Ex Ey*),
        S3=2 Im(Ex* Ey), time factor exp(-i w t), S3>0 for left circular polarization (counter-clockwise for an
        observer looking toward the source). They are computed in the right-handed basis (u_s, -u_p, v), i.e.,
        Ex=Es, Ey=-Ep, because the SHADOW basis (u_s, u_p, v), with u_p = u_s x v, is left-handed. Therefore S2
        has the opposite sign of the SHADOW3 column 32 (S0, S1 and S3 are as in SHADOW3).

        nolost : int, optional
            * 0=return all rays,
            * 1=Return only good rays (non-lost rays),
            * 2=Return only lost rays.

        Returns
        -------
        numpy array
            the required array (a copy).

        """
        if column == -11: column = 26

        if not (1 <= column <= 44):
            raise ValueError("Invalid column number %s: it must be in [1, 44] (or -11 for the photon energy)" % repr(column))

        if column <= 18:
            out = self.rays[:,column-1]
        else:
            column_index = column - 1
            ray = self.rays

             # if colu mn_index==10: out =  ray[:,column_index]/A2EV
            if column == 19: out =  2*numpy.pi*1.0e8/ray[:,10]
            if column == 20: out =  numpy.sqrt(ray[:,0]*ray[:,0]+ray[:,1]*ray[:,1]+ray[:,2]*ray[:,2])
            if column == 21: out =  numpy.arccos(ray[:,4])
            if column == 22: out =  numpy.sqrt(numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [6,7,8,15,16,17] ]),axis=0))
            if column == 23: out =  numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [6,7,8,15,16,17] ]),axis=0)
            if column == 24: out =  numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [6,7,8] ]),axis=0)
            if column == 25: out =  numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [15,16,17] ]),axis=0)
            if column == 26: out =  ray[:,10]/A2EV
            if column == 27: out =  ray[:,3]*ray[:,10]*1.0e-8
            if column == 28: out =  ray[:,4]*ray[:,10]*1.0e-8
            if column == 29: out =  ray[:,5]*ray[:,10]*1.0e-8
            if column == 30:
                E2s = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [6,7,8] ]),axis=0)
                E2p = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [15,16,17] ]),axis=0)
                out =  E2p + E2s
            if column ==31:
                E2s = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [6,7,8] ]),axis=0)
                E2p = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [15,16,17] ]),axis=0)
                out =  E2s - E2p
            if column == 32: # sign opposite to SHADOW3, see Notes in docstring
                E2s = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [6,7,8] ]),axis=0)
                E2p = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [15,16,17] ]),axis=0)
                Cos = numpy.cos(ray[:,13]-ray[:,14])
                out =  -2*numpy.sqrt(E2s*E2p)*Cos
            if column == 33:
                E2s = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [6,7,8] ]),axis=0)
                E2p = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [15,16,17] ]),axis=0)
                Sin = numpy.sin(ray[:,13]-ray[:,14])
                out =  2*numpy.sqrt(E2s*E2p)*Sin

            if column == 34:
                out =  numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [6,7,8,15,16,17] ]),axis=0) *\
                ray[:,10]/A2EV

            if column == 35:
                out = numpy.abs(numpy.arcsin(ray[:,3]))
            if column == 36:
                out = numpy.abs(numpy.arcsin(ray[:,5]))
            if column == 37:
                f =  ray[:, 10 - 1]
                w =  numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [6,7,8,15,16,17] ]),axis=0)
                xp = ray[:, 4 - 1]
                if nolost == 1:
                    findices  = numpy.where(f > 0.0)
                    if len(findices[0])==0:
                        col_mean = numpy.average(xp, weights=w)
                    else:
                        col_mean = numpy.average(xp[findices], weights=w[findices])
                else:
                    col_mean = numpy.average(xp, weights=w)
                out = numpy.abs(numpy.arcsin(xp - col_mean))
            if column == 38:
                f  = ray[:, 10 - 1]
                w  = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [6,7,8,15,16,17] ]),axis=0)
                zp = ray[:, 6 - 1]
                if nolost == 1:
                    findices  = numpy.where(f > 0.0)
                    if len(findices[0])==0:
                        col_mean = numpy.average(zp, weights=w)
                    else:
                        col_mean = numpy.average(zp[findices], weights=w[findices])
                else:
                    col_mean = numpy.average(zp, weights=w)

                out = numpy.abs(numpy.arcsin(zp - col_mean))
            if column == 39:
                out = ray[:, 14 - 1] - ray[:, 15 - 1]
            if column == 40:
                E2s = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [6,7,8] ]),axis=0)
                out = numpy.sqrt(E2s) * numpy.exp(1j * ray[:, 14 - 1])
            if column == 41:
                E2p = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [15,16,17] ]),axis=0)
                out = numpy.sqrt(E2p) * numpy.exp(1j * ray[:, 15 - 1])
            if column ==42:
                E2s = numpy.sum(numpy.array([ ray[:,i] * ray[:,i] for i in [6,7,8] ]),axis=0)
                E2p = numpy.sum(numpy.array([ ray[:,i] * ray[:,i] for i in [15,16,17] ]),axis=0)
                out =  (E2s - E2p) / (E2s + E2p)
            if column == 43: # sign opposite to SHADOW3, see Notes in docstring
                E2s = numpy.sum(numpy.array([ ray[:,i] * ray[:,i] for i in [6,7,8] ]),axis=0)
                E2p = numpy.sum(numpy.array([ ray[:,i] * ray[:,i] for i in [15,16,17] ]),axis=0)
                Cos = numpy.cos(ray[:,13] - ray[:,14])
                out =  -2 * numpy.sqrt(E2s * E2p) * Cos / (E2s + E2p)
            if column == 44:
                E2s = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [6,7,8] ]),axis=0)
                E2p = numpy.sum(numpy.array([ ray[:,i]*ray[:,i] for i in [15,16,17] ]),axis=0)
                Sin = numpy.sin(ray[:,13] - ray[:,14])
                out =  2 * numpy.sqrt(E2s * E2p) * Sin / (E2s + E2p)

        if nolost == 0:
            return out.copy()

        if nolost == 1:
            f  = numpy.where(self.rays[:,9] > 0.0)
            if len(f[0])==0:
                print ('Beam.get_column: no GOOD rays, returning empty array')
                return numpy.empty(0)
            return out[f].copy()

        if nolost == 2:
            f  = numpy.where(self.rays[:,9] < 0.0)
            if len(f[0])==0:
                print ('Beam.get_column: no BAD rays, returning empty array')
                return numpy.empty(0)
            return out[f].copy()

    def get_columns(self, columns, nolost=0):
        """
        Returns a numpy array with the values of the rays several selected column.

        The column numbers can be 1:18 (stored data) or > 18 for other parameters
        calculated from the 18 stored ones.

        Parameters
        ----------
        columns : list
            The number of the columns (column numbers start from 1).

        nolost : int, optional
            * 0=return all rays,
            * 1=Return only good rays (non-lost rays),
            * 2=Return only lost rays.

        Returns
        -------
        numpy array
            the required array (N, len(columns)).

        See Also
        --------
        shadow4.S4Beam.get_column

        """
        ret = []
        if isinstance(columns, int): return self.get_column(columns,nolost=nolost)
        for c in columns:
            ret.append(self.get_column(c,nolost=nolost))
        return numpy.array(tuple(ret))

    def get_standard_deviation(self,col, nolost=1, ref=0):
        """
        Returns the weighted standard deviation of one variable in the beam.

        Parameters
        ----------
        col : int
            The column number.

        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays),
            * 2=use only lost rays.

        ref : int, optional
            ref: 0 = no weight, other value = weight with intensity (col23)

        Returns
        -------
        float
            the st dev.

        """
        x = self.get_column(col, nolost=nolost)
        if ref == 0:
            return x.std()
        else:
            w = self.get_column(23, nolost=nolost)
            average = numpy.average(x, weights=w)
            variance = numpy.average( (x-average)**2, weights=w)
            return(numpy.sqrt(variance))

    def get_average(self, col, nolost=1, ref=0):
        """
        Returns the weighted average of one variable in the beam.

        Parameters
        ----------
        col : int
            The column number.


        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays),
            * 2=use only lost rays.

        ref : int, optional
            ref: 0 = no weight, other value = weight with intensity (col23)

        Returns
        -------
        float
            the average value.

        """
        x = self.get_column(col, nolost=nolost)
        if ref == 0:
            return numpy.mean(x)
        else:
            w = self.get_column(23, nolost=nolost)
            return numpy.average(x, weights=w)

    def intensity(self, nolost=0):
        """
        Returns the intensity of the beam.

        Parameters
        ----------

        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays),
            * 2=use only lost rays.


        Returns
        -------
        float
            total intensity.

        """
        w = self.get_column(23, nolost=nolost)
        return w.sum()

    def get_good_range(self, icol, nolost=0):
        """
        Computes a good limits for a given column. Typically used for plots.

        Parameters
        ----------
        icol: int
            the column number (SHADOW convention, starting from 1)

        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays),
            * 2=use only lost rays.

        Returns
        -------
        list
            [rmin,rmax] the selected range

        """
        col = self.get_column(icol, nolost=nolost)
        if col.size == 0:
            return [-1, 1]
        rmin = min(col)
        rmax = max(col)
        if rmin > 0.0:
            rmin = rmin * 0.95
        else:
            rmin = rmin * 1.05
        if rmax < 0.0:
            rmax = rmax * 0.95
        else:
            rmax = rmax * 1.05
        if rmin == rmax:
            rmin = rmin * 0.95
            rmax = rmax * 1.05
        if rmin == 0.0 and rmax == 0:
            rmin = -1.0
            rmax = 1.0
        return [rmin, rmax]

    def get_local_directions_sigma_pi(self, vNormal, vIn=None):
        """
        Given a direction N (normal to a surface), this routine calculates the "local sigma and pi"
        directions, or the unitary vectors perpendicular and parallel to the scattering plane, respectively.
        The scattering plane is defines as the plane that contains N and the ray direction vIn.

        Parameters
        ----------
        vNormal: numpy array
            An array of vectors (npoints, 3) with the normal N.
        vIn: numpy array, optional
            The array of vectors with the incident direction. If None, it uses the direction in the S4Beam.

        Returns
        -------
            tuple:
            (direction_sigma, direction_pi) the two unitary array of vectors with the sigma and pi-directions.
        """
        if vNormal.shape[1] != 3:
            raise Exception("vNormal must be an array of vectors (npoints, 3).")

        if vIn is None: vIn = self.get_columns([4, 5, 6]).T

        E_S = self.get_columns([7, 8, 9]).T
        E_P = self.get_columns([16, 17, 18]).T

        # ! * ... we have to compute
        # ! * some angles, namely the sine of the incidence angle and the sine
        # ! * of the A vector with the normal. Also, the polarized light is
        # ! * treated as a superposition of two orthogonal A vectors with the appropriate
        # ! * phase relation. These two incoming vectors have to be resolved into the
        # ! * local S- and P- component with a new phase relation.
        # ! * A_VEC will be rotated later, once the amplitude will have been determined.
        #      	CALL	CROSS 	(VVIN,VNOR,AS_TEMP)	! vector pp. to inc.pl.
        #      	IF (M_FLAG.EQ.1) THEN
        # 	        CALL	DOT	(AS_VEC,AS_VEC,AS2)
        # 	        CALL	DOT	(AP_VEC,AP_VEC,AP2)
        # 	        IF (AS2.NE.0)	THEN
        #              	 DO 499 I=1,3
        #  499   	            AS_TEMP(I) = AS_VEC(I)
        # 	        ELSE
        # 	             DO 599 I=1,3
        #  599	            AS_TEMP(I) = AP_VEC(I)
        # 	        END IF
        #      	END IF
        #      	CALL	NORM  	(AS_TEMP,AS_TEMP)	! Local unit As vector
        # CALL	CROSS	(AS_TEMP,VVIN,AP_TEMP)
        # CALL	NORM	(AP_TEMP,AP_TEMP)	! Local unit Ap vector

        v_S = vector_cross(vIn, vNormal)  # AS_TEMP
        v_Smod = vector_modulus(v_S)
        mask = (v_Smod == 0.0)
        if mask.any():
            print(">>>>>>>>>> FOUND A ZERO!!!!!")
            if v_Smod.sum() > 0:
                v_S[mask, 0] = E_S[mask, 0]
                v_S[mask, 1] = E_S[mask, 1]
                v_S[mask, 2] = E_S[mask, 2]
            else:
                v_S[mask, 0] = E_P[mask, 0]
                v_S[mask, 1] = E_P[mask, 1]
                v_S[mask, 2] = E_P[mask, 2]

        v_P = vector_cross(v_S, vIn)
        uS = vector_norm(v_S)
        uP = vector_norm(v_P)

        return vector_norm(v_S), vector_norm(v_P)

    def get_jones(self, nolost=0, use_standard=0):
        """
        Computes Jones vector.

        Parameters
        ----------
        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays),
            * 2=use only lost rays.
        use_standard : int, optional
            * 0=SHADOW convention (default), 1=standard convention. See get_jones_components().

        Returns
        -------
        numpy.array
            The two components of the Jones vector for the rays. Shape: (nrays, 2).

        """
        j0, j1 = self.get_jones_components(nolost=nolost, use_standard=use_standard)
        J = numpy.zeros((j0.size, 2), dtype=complex)
        J[:, 0] = j0
        J[:, 1] = j1
        return J

    def get_jones_components(self, nolost=0, use_standard=0):
        """
        Computes the components Jones vector.

        Parameters
        ----------
        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays),
            * 2=use only lost rays.
        use_standard : int, optional
            * 0 (default): SHADOW convention, components along (u_s, u_p), with u_p = u_s x v. This basis
              (u_s, u_p, v) is left-handed: u_s x u_p = -v.
            * 1: standard convention, components along the right-handed basis (u_s, -u_p, v), i.e., the second
              component changes sign. This is the convention of the Stokes parameters (columns 30-33) and of
              Jones/Mueller formulas in the literature.

        Returns
        -------
        tuple
            The two components of the Jones vector for the rays (j0, j1).

        """
        intS = self.get_column(24, nolost=nolost)
        intP = self.get_column(25, nolost=nolost)
        phiS = self.get_column(14, nolost=nolost)
        phiP = self.get_column(15, nolost=nolost)
        j0 = numpy.sqrt(intS) * numpy.exp(1j * phiS)
        j1 = numpy.sqrt(intP) * numpy.exp(1j * phiP)
        if use_standard: j1 = -j1
        return j0,j1

    def get_polarization_ellipse(self, flag_return=0, iray=0, nolost=1):
        """
        Computes the polarization ellipse from the Stokes parameters of the rays (columns 30-33).

        The ellipse is described in the standard (right-handed) frame (x, y, k) = (u_s, -u_p, v), as seen by an
        observer placed downstream and looking toward the source, with time dependence exp(-i w t)
        (conventions of C. Detlefs et al., Eur. Phys. J. Special Topics 208, 359 (2012)).

        Parameters
        ----------
        flag_return : int, optional
            * 0 (default): ellipse of the polarized part of the beam, from the Stokes parameters averaged over the
              rays. It assumes that the u_s directions of the rays are approximately parallel.
            * 1: ellipses of all the rays (the values are arrays with the number of rays as last dimension).
            * 2: ellipse of the ray iray.
        iray : int, optional
            The index of the ray (among the rays selected by nolost). Used only with flag_return=2.
        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays) (default),
            * 2=use only lost rays.

        Returns
        -------
        dict
            * "psi": azimuth of the major axis, measured from x (u_s) counter-clockwise, in [0, pi) (rad).
              For circular polarization it is undefined and set to zero.
            * "chi": ellipticity angle, tan|chi| = b/a, in [-pi/4, pi/4] (rad). chi > 0 (S3 > 0) is left-handed
              (counter-clockwise rotation for the observer), chi < 0 is right-handed, chi = 0 is linear.
            * "a", "b": semi-major and semi-minor axes (a**2 + b**2 = polarized intensity = dop * S0).
            * "S": Stokes parameters (S0, S1, S2, S3), shape (4,) or (4, nrays).
            * "P": normalized Stokes parameters (P1, P2, P3) = (S1, S2, S3) / S0, shape (3,) or (3, nrays).
            * "dop": degree of polarization. It is one for a single ray (every ray is fully polarized), and it
              can be smaller than one for the average over the rays (flag_return=0).

        Examples
        --------
        Ellipse of the beam, and data to plot it (curve along x = u_s, y = -u_p):

        >>> ell = beam.get_polarization_ellipse(flag_return=0)
        >>> print(numpy.degrees(ell["psi"]), numpy.degrees(ell["chi"]), ell["dop"])
        >>> x, y = S4Beam.get_polarization_ellipse_curve(ell)
        >>> # plt.plot(x, y); plt.gca().set_aspect('equal')

        Ellipses of all the rays (e.g., histogram of the ellipticity, or curves of the first 20 rays):

        >>> ell = beam.get_polarization_ellipse(flag_return=1)
        >>> # plt.hist(numpy.degrees(ell["chi"]), bins=100)
        >>> X, Y = S4Beam.get_polarization_ellipse_curve(ell)       # shape (nrays, npoints)
        >>> # for i in range(20): plt.plot(X[i], Y[i])

        Ellipse of a single ray, and its axes:

        >>> ell = beam.get_polarization_ellipse(flag_return=2, iray=0)
        >>> x, y = S4Beam.get_polarization_ellipse_curve(ell)
        >>> a, b, psi = ell["a"], ell["b"], ell["psi"]
        >>> # plt.plot([-a * numpy.cos(psi), a * numpy.cos(psi)], [-a * numpy.sin(psi), a * numpy.sin(psi)])  # major
        >>> # plt.plot([b * numpy.sin(psi), -b * numpy.sin(psi)], [-b * numpy.cos(psi), b * numpy.cos(psi)])  # minor

        """
        S0, S1, S2, S3 = [self.get_column(col, nolost=nolost) for col in [30, 31, 32, 33]]
        if flag_return == 0:
            S0, S1, S2, S3 = S0.mean(), S1.mean(), S2.mean(), S3.mean()
        elif flag_return == 2:
            S0, S1, S2, S3 = S0[iray], S1[iray], S2[iray], S3[iray]
        elif flag_return != 1:
            raise ValueError("flag_return must be 0 (average), 1 (all rays) or 2 (ray iray)")

        with numpy.errstate(divide='ignore', invalid='ignore'):          # rays with zero intensity give nan
            Ipol = numpy.sqrt(S1 ** 2 + S2 ** 2 + S3 ** 2)                 # polarized intensity
            dop = Ipol / S0
            psi = numpy.mod(0.5 * numpy.arctan2(S2, S1), numpy.pi)         # azimuth of the major axis, [0, pi)
            psi = numpy.where(numpy.isclose(psi, numpy.pi), 0.0, psi)      # pi - epsilon is the same direction as 0
            psi = numpy.where(numpy.sqrt(S1 ** 2 + S2 ** 2) < 1e-6 * S0, 0.0, psi)  # circular: psi undefined
            chi = 0.5 * numpy.arcsin(numpy.clip(S3 / Ipol, -1, 1))       # ellipticity angle, > 0 left-handed
            a = numpy.sqrt(Ipol) * numpy.cos(chi)                         # semi-axes
            b = numpy.sqrt(Ipol) * numpy.abs(numpy.sin(chi))
            P = numpy.array([S1 / S0, S2 / S0, S3 / S0])
        S = numpy.array([S0, S1, S2, S3])
        if flag_return != 1: psi = float(psi)
        return dict(psi=psi, chi=chi, a=a, b=b, S=S, P=P, dop=dop)

    @classmethod
    def get_polarization_ellipse_curve(cls, ell, npoints=361):
        """
        Computes the curve of the polarization ellipse(s) returned by get_polarization_ellipse(), for plotting.

        The ellipse with semi-axes (a, b) is rotated by psi. It starts on the major axis and is traced in the sense
        of rotation of the electric field for increasing time: counter-clockwise for chi > 0 (left-handed), clockwise
        for chi < 0 (right-handed), for an observer looking toward the source.

        Parameters
        ----------
        ell : dict
            The output of get_polarization_ellipse().
        npoints : int, optional
            The number of points over one period.

        Returns
        -------
        tuple
            (x, y), the components along x = u_s and y = -u_p. Shape (npoints,) for a single ellipse
            (flag_return=0 or 2), or (nrays, npoints) for all the rays (flag_return=1).

        """
        tau = numpy.linspace(0, 2 * numpy.pi, npoints)
        a, b, psi, chi = [numpy.asarray(ell[k])[..., numpy.newaxis] for k in ["a", "b", "psi", "chi"]]
        xx = a * numpy.cos(tau)
        yy = numpy.sign(chi) * b * numpy.sin(tau)
        return xx * numpy.cos(psi) - yy * numpy.sin(psi), xx * numpy.sin(psi) + yy * numpy.cos(psi)

    @classmethod
    def jones_matrix_standard_to_shadow(cls, J00, J01, J10, J11):
        """
        Converts a Jones matrix from the standard convention (basis (u_s, -u_p, v), right-handed) to the SHADOW
        convention (basis (u_s, u_p, v), left-handed): J_shadow = F J_std F, with F = diag(1, -1).
        The conversion is its own inverse, so it also converts from SHADOW to standard.

        Diagonal elements are not changed; the off-diagonal (sigma-pi coupling) elements change sign.

        Parameters
        ----------
        J00, J01, J10, J11 : complex or numpy arrays
            The Jones matrix elements [[J00, J01], [J10, J11]] (i.e., r_ss, r_sp, r_ps, r_pp).

        Returns
        -------
        tuple
            (J00, J01, J10, J11) in the other convention.
        """
        return J00, -J01, -J10, J11

    def get_efield_directions(self, nolost=0):
        """
        Computes the directions of the electric vector field.

        Parameters
        ----------
        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays),
            * 2=use only lost rays.

        Returns
        -------
        tuple
            (e_S, e_P) the directions (array(nrays, 3)) for the S and P components of the electric field.

        """
        vOut = self.get_columns([4, 5, 6], nolost=nolost).T
        E_S  = self.get_columns([7, 8, 9], nolost=nolost).T
        E_P  = self.get_columns([16, 17, 18], nolost=nolost).T
        modE_S = vector_modulus(E_S)
        modE_P = vector_modulus(E_P)

        # Three mutually-exclusive, vectorized cases (replaces a per-ray Python loop):
        #  1) S intensity present: e_S = E_S/|E_S| ; e_P = e_S x vOut
        #  2) S zero, P present:   e_P = E_P/|E_P| ; e_S = vOut x e_P
        #  3) both zero:           e_S = vOut x z_hat ; e_P = e_S x vOut
        has_S = modE_S > 0
        has_P_only = (~has_S) & (modE_P > 0)

        safe_modE_S = numpy.where(has_S, modE_S, 1.0)
        safe_modE_P = numpy.where(has_P_only, modE_P, 1.0)

        e_S_case1 = E_S / safe_modE_S[:, numpy.newaxis]
        e_P_case1 = vector_cross(e_S_case1, vOut)

        e_P_case2 = E_P / safe_modE_P[:, numpy.newaxis]
        e_S_case2 = vector_cross(vOut, e_P_case2)

        z_hat = numpy.zeros_like(vOut)
        z_hat[:, 2] = 1.0
        e_S_case3 = vector_cross(vOut, z_hat)
        e_P_case3 = vector_cross(e_S_case3, vOut)

        has_S_col = has_S[:, numpy.newaxis]
        has_P_only_col = has_P_only[:, numpy.newaxis]

        e_S = numpy.where(has_S_col, e_S_case1, numpy.where(has_P_only_col, e_S_case2, e_S_case3))
        e_P = numpy.where(has_S_col, e_P_case1, numpy.where(has_P_only_col, e_P_case2, e_P_case3))

        return e_S, e_P


    def isnan(self, verbose=1):
        """
        Informs on the existence of nan and returns the number of rays with nan.

        Parameters
        ----------
        verbose : int, optional
            * 0=No,
            * 1=verbose output.


        Returns
        -------
        tuple
            (N1_all, N1_good) the number of rays with nan in all rays (N1_all) and in good rays (N1_good).

        """
        x = self.get_rays(nolost=0)
        N0_all = numpy.isnan(x).sum()
        N1_all = numpy.isnan(x.sum(axis=1)).sum()

        x = self.get_rays(nolost=1)
        N0_good = numpy.isnan(x).sum()
        N1_good = numpy.isnan(x.sum(axis=1)).sum()

        if verbose:
            print("Number if nan in all rays: ",            N0_all)
            print("Number of rays with nan in all rays: ",  N1_all)
            print("Number nan in good rays: ",              N0_good)
            print("Number of rays with nan in good rays: ", N1_good)

        return N1_all, N1_good

    def fixnan(self, value=0.0):
        """
        Replaces nan by zero (or other value).

        Parameters
        ----------
        value : float, optional
            The replacement value.

        """
        N_all, N_good = self.isnan(verbose=0)
        if N_all > 0:
            self.rays[numpy.isnan(self.rays)] = value

        if N_good > 0:
            print("**WARNING: Fixed nan values in rays that are good! **")

    #
    # tools
    #
    def histo1(self, col, xrange=None, nbins=50, nolost=0, ref=0,
               write=None, factor=1.0, calculate_widths=1, calculate_hew=0):
        """
        Calculate the histogram of a column, simply counting the rays, or weighting with another column.

        It returns a dictionary which contains the histogram data.

        Parameters
        ----------
        col : int
            the number of the chosen column.

        xrange : 2 elements tuple or list, optional
            tuple or list describing the interval of interest for x, the data read from the chosen column.
                      (default: None, thus using min and max of the array)

        nbins : int, optional
            number of bins of the histogram.

        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays),
            * 2=use only lost rays.

        ref : int (or str), optional
                 * 0, None, "no", "NO" or "No":   only count the rays.
                 * 23, "Yes", "YES" or "yes":     weight with intensity (look at col=23 |E|^2 total intensity).
                 * other value: use that column as weight.

        write : str, optional
                file name with the histogram (default=None, do not write any file).

        factor : float, optional
            a scalar factor to multiply the selected column before histogramming
            (e.g., for changing scale from cm to um then factor=1e4).

        calculate_widths : int, optional
            * 0: do not calculate full-width at half-maximum (FWHM),
            * 1: Do calculate FWHM.

        calculate_hew : int, optional
            * 0: do not calculate Half-Energy Width (HEW),
            * 1: Do calculate HEW.

        Returns
        -------
        dict
            a python dictionary with the calculated histogram. Some of the keys are:
                 'error', 'col', 'write', 'nolost', 'nbins', 'xrange', 'factor'
                 'histogram', 'bins', 'histogram_sigma', 'bin_center', 'bin_left', 'bin_right',
                 'intensity', 'fwhm', 'nrays', 'good_rays', 'lost_rays'.

        """
        # initialize return value
        ticket = {'error': 1}

        # coli = col - 1
        if ref == None: ref = 0
        if ref == "No": ref = 0
        if ref == "NO": ref = 0
        if ref == "no": ref = 0

        if ref == "Yes": ref = 23
        if ref == "YES": ref = 23
        if ref == "yes": ref = 23

        if ref == 1:
            print(
                "Shadow.S4Beam.histo1: Warning: weighting with column 1 (X) [not with intensity as may happen in old versions]")

        # copy the inputs
        ticket['col'] = col
        ticket['write'] = write
        ticket['nolost'] = nolost
        ticket['nbins'] = nbins
        ticket['xrange'] = xrange

        ticket['factor'] = factor
        ticket['ref'] = ref

        if ref == 0:
            x = self.get_column(col, nolost=nolost)
            w = numpy.ones(len(x))
        else:
            x, w = self.get_columns((col, ref), nolost=nolost)

        if factor != 1.0: x *= factor

        if len(x) == 0: # no rays
            ticket['error'] = 0
            ticket['histogram'] = ticket['bins'] = ticket['bin_center'] = \
                ticket['histogram_path'] =  ticket['bin_path'] = numpy.empty(0)
            ticket['histogram_sigma'] = 0.0
            ticket['bin_left'] = ticket['bin_right'] = ticket['intensity'] = numpy.nan
            ticket['xrange'] = xrange
            ticket['nrays'] = self.get_number_of_rays(nolost=0)
            ticket['good_rays'] = 0
            ticket['fwhm'] = None

            if calculate_widths > 0:
                ticket['fwhm_subpixel'] = None
                ticket['fwhm_coordinates'] = ticket['fwhm_subpixel_coordinates'] =(numpy.nan, numpy.nan)
            if calculate_widths == 2: ticket["fw25%m"] = ticket["fw75%m"] = None
            if calculate_hew:         ticket["hew"] = numpy.nan
        else:
            if xrange == None: xrange = [x.min(), x.max()]

            h, bins = numpy.histogram(x, bins=nbins, range=xrange, weights=w)
            # evaluate the histogram with squares of the weight for error calculations
            h2, _ = numpy.histogram(x, bins=nbins, range=xrange, weights=(w * w))

            # Evaluation of histogram error.
            # See Pag 17 in Salvat, Fernandez-Varea and Sempau
            # Penelope, A Code System for Monte Carlo Simulation of Electron and Photon Transport, AEN NEA  (2003)
            #
            # See James, Rep. Prog. Phys., Vol 43 (1980) pp 1145-1189 (special attention to pag. 1184)
            h_sigma = numpy.sqrt(h2 - h * h / float(len(w)))

            bin_center = bins[:-1] + (bins[1] - bins[0]) * 0.5

            if write != None and write != "":
                f = open(write, 'w')
                f.write('#F %s \n' % (write))
                f.write('#C This file has been created using Shadow.Beam.histo1() \n')
                f.write('#C COLUMN 1 CORRESPONDS TO ABSCISSAS IN THE CENTER OF EACH BIN\n')
                f.write('#C COLUMN 2 CORRESPONDS TO ABSCISSAS IN THE THE LEFT CORNER OF THE BIN\n')
                f.write('#C COLUMN 3 CORRESPONDS TO INTENSITY\n')
                f.write('#C COLUMN 4 CORRESPONDS TO ERROR: SIGMA_INTENSITY\n')
                f.write('#C col = %d\n' % (col))
                f.write('#C nolost = %d\n' % (nolost))
                f.write('#C nbins = %d\n' % (nbins))
                f.write('#C ref = %d\n' % (ref), )
                f.write(' \n')
                f.write('#S 1 histogram\n')
                f.write('#N 4\n')
                f.write('#L X1  X2  Y  YERR\n')
                for i in range(len(h)):
                    f.write('%f\t%f\t%f\t%f\n' % ((bins[i] + bins[i + 1]) * 0.5, bins[i], h[i], h_sigma[i]))
                f.close()
                print('histo1: file written to disk: %s' % (write))

            # output
            ticket['error'] = 0
            ticket['histogram'] = h
            ticket['bins'] = bins
            ticket['histogram_sigma'] = h_sigma
            ticket['bin_center'] = bin_center
            ticket['bin_left'] = bins[:-1]
            ticket['bin_right'] = bins[:-1] + (bins[1] - bins[0])
            ticket['xrange'] = xrange
            ticket['intensity'] = self.intensity(nolost=nolost)
            ticket['fwhm'] = None
            ticket['nrays'] = self.get_number_of_rays(nolost=0)
            ticket['good_rays'] = self.get_number_of_rays(nolost=1)
            ticket['lost_rays'] = self.get_number_of_rays(nolost=2)

            # for practical purposes, writes the points the will define the histogram area
            tmp_b = []
            tmp_h = []
            for s, t, v in zip(ticket["bin_left"], ticket["bin_right"], ticket["histogram"]):
                tmp_b.append(s)
                tmp_h.append(v)
                tmp_b.append(t)
                tmp_h.append(v)
            ticket['histogram_path'] = numpy.array(tmp_h)
            ticket['bin_path'] = numpy.array(tmp_b)

            if calculate_widths > 0:
                # CALCULATE fwhm
                tt = numpy.where(h >= max(h) * 0.5)
                if h[tt].size > 1:
                    binSize = bins[1] - bins[0]
                    ticket['fwhm'] = binSize * (tt[0][-1] - tt[0][0])
                    ticket['fwhm_coordinates'] = (bin_center[tt[0][0]], bin_center[tt[0][-1]])

                # CALCULATE fwhm with subpixel resolution (as suggested by A Wojdyla)
                ixl_e = tt[0][0]
                ixr_e = tt[0][-1]
                try:
                    xl = ixl_e - (h[ixl_e] - max(h) * 0.5) / (h[ixl_e] - h[ixl_e - 1])
                    xr = ixr_e - (h[ixr_e] - max(h) * 0.5) / (h[ixr_e + 1] - h[ixr_e])
                    ticket['fwhm_subpixel'] = binSize * numpy.abs(xr - xl)
                    ticket['fwhm_subpixel_coordinates'] = \
                        (numpy.interp(xl, range(bin_center.size), bin_center),
                         numpy.interp(xr, range(bin_center.size), bin_center))
                except:
                    ticket['fwhm_subpixel'] = None

            if calculate_widths == 2:
                # CALCULATE FW at 25% HEIGHT
                tt = numpy.where(h >= max(h) * 0.25)
                if h[tt].size > 1:
                    binSize = bins[1] - bins[0]
                    ticket['fw25%m'] = binSize * (tt[0][-1] - tt[0][0])
                else:
                    ticket["fw25%m"] = None

                # CALCULATE FW at 75% HEIGHT
                tt = numpy.where(h >= max(h) * 0.75)
                if h[tt].size > 1:
                    binSize = bins[1] - bins[0]
                    ticket['fw75%m'] = binSize * (tt[0][-1] - tt[0][0])
                else:
                    ticket["fw75%m"] = None

            if calculate_hew:
                # CALCULATE HALF-ENERGY-WIDTH
                cdf = numpy.cumsum(ticket["histogram"])
                cdf /= cdf.max()
                hew1 = float(bin_center[numpy.argwhere(cdf > 0.25)][0])
                hew2 = float(bin_center[numpy.argwhere(cdf > 0.75)][0])
                ticket["hew"] = hew2 - hew1


        return ticket

    def histo2(self, col_h, col_v, nbins=25, ref=23, nbins_h=None, nbins_v=None, nolost=0,
               xrange=None, yrange=None, calculate_widths=1):
        """
        Performs 2d histogram. Typically used to prepare data for a plotxy plot.
        It uses histogram2d for calculations.

        Note that this shadow4.S4Beam.histo2 was previously called Shadow.Beam.plotxy in shadow3.

        Parameters
        ----------
        col_h: int
            the horizontal column.

        col_v: int
            the vertical column.

        nbins: int
            The number of bins.

        ref : int (or str), optional
                 * 0, None, "no", "NO" or "No":   only count the rays.
                 * 23, "Yes", "YES" or "yes":     weight with intensity (look at col=23 |E|^2 total intensity).
                 * other value: use that column as weight.

        nbins_h: int
            number of bins in H.

        nbins_v: int
            number of bins in V.

        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays),
            * 2=use only lost rays.

        xrange: tuple or list:
            range for H.

        yrange: tuple or list
            range for V.

        calculate_widths: int
            * 0=No,
            * 1=calculate FWHM (default),
            * 2=Calculate FWHM and FW at 25% and 75% if Maximum.

        Returns
        -------
        dict
            a dictionary with the histogram and all the data needed (e.g. for a plot).

        """
        ticket = {'error':1}

        if ref == None: ref = 0
        if ref == "No": ref = 0
        if ref == "NO": ref = 0
        if ref == "no": ref = 0

        if ref == "Yes": ref = 23
        if ref == "YES": ref = 23
        if ref == "yes": ref = 23

        if ref == 1:
              print("shadow4.S4Beam.histo2: Warning: weighting with column 1 (X) [not with intensity]")

        if nbins_h == None: nbins_h = nbins
        if nbins_v == None: nbins_v = nbins

        # copy the inputs
        ticket['col_h'] = col_h
        ticket['col_v'] = col_v
        ticket['nolost'] = nolost
        ticket['nbins_h'] = nbins_h
        ticket['nbins_v'] = nbins_v
        ticket['ref'] = ref

        (col1,col2) = self.get_columns((col_h,col_v),nolost=nolost)

        if len(col1) == 0 or len(col2) == 0:# no rays
            ticket['xrange'] = xrange
            ticket['yrange'] = yrange
            ticket['bin_h_edges'] = ticket['bin_v_edges'] = ticket['bin_h_left'] = \
                ticket['bin_v_left'] = ticket['bin_h_right'] = ticket['bin_v_right'] = \
                ticket['histogram'] = ticket['histogram_h'] = ticket['histogram_v'] = numpy.empty(0)
            ticket['bin_h_center'] = ticket['bin_v_center'] = ticket['intensity'] = numpy.nan
            ticket['nrays'] = self.get_number_of_rays(nolost=0)
            ticket['good_rays'] = 0
            ticket['lost_rays'] = 0
            ticket['fwhm_h'] = ticket['fwhm_v'] = None
            if calculate_widths > 0:  ticket['fwhm_coordinates_h'] = ticket['fwhm_coordinates_v'] = (numpy.nan, numpy.nan)
            if calculate_widths == 2: ticket["fw25%m_h"] = ticket["fw75%m_h"] = ticket["fw25%m_v"] = ticket["fw75%m_v"] = None
        else:
            if xrange==None: xrange = self.get_good_range(col_h,nolost=nolost)
            if yrange==None: yrange = self.get_good_range(col_v,nolost=nolost)
            if ref == 0:
                weights = col1*0+1
            else:
                weights = self.get_column(ref,nolost=nolost)

            (hh,xx,yy) = numpy.histogram2d(col1, col2, bins=[nbins_h,nbins_v], range=[xrange,yrange], weights=weights)

            ticket['xrange'] = xrange
            ticket['yrange'] = yrange
            ticket['bin_h_edges'] = xx
            ticket['bin_v_edges'] = yy
            ticket['bin_h_left'] = numpy.delete(xx,-1)
            ticket['bin_v_left'] = numpy.delete(yy,-1)
            ticket['bin_h_right'] = numpy.delete(xx,0)
            ticket['bin_v_right'] = numpy.delete(yy,0)
            ticket['bin_h_center'] = 0.5*(ticket['bin_h_left']+ticket['bin_h_right'])
            ticket['bin_v_center'] = 0.5*(ticket['bin_v_left']+ticket['bin_v_right'])
            ticket['histogram'] = hh
            ticket['histogram_h'] = hh.sum(axis=1)
            ticket['histogram_v'] = hh.sum(axis=0)
            ticket['intensity'] = self.intensity(nolost=nolost)
            ticket['nrays'] = self.get_number_of_rays(nolost=0)
            ticket['good_rays'] = self.get_number_of_rays(nolost=1)
            ticket['lost_rays'] = self.get_number_of_rays(nolost=2)

            # CALCULATE fwhm

            if calculate_widths > 0:
                h = ticket['histogram_h']
                tt = numpy.where(h>=max(h)*0.5)
                if h[tt].size > 1:
                    binSize = ticket['bin_h_center'][1]-ticket['bin_h_center'][0]
                    ticket['fwhm_h'] = binSize*(tt[0][-1]-tt[0][0])
                    ticket['fwhm_coordinates_h'] = (ticket['bin_h_center'][tt[0][0]],ticket['bin_h_center'][tt[0][-1]])
                else:
                    ticket["fwhm_h"] = None

                h = ticket['histogram_v']
                tt = numpy.where(h>=max(h)*0.5)
                if h[tt].size > 1:
                    binSize = ticket['bin_v_center'][1]-ticket['bin_v_center'][0]
                    ticket['fwhm_v'] = binSize*(tt[0][-1]-tt[0][0])
                    ticket['fwhm_coordinates_v'] = (ticket['bin_v_center'][tt[0][0]],ticket['bin_v_center'][tt[0][-1]])
                else:
                    ticket["fwhm_v"] = None

            if calculate_widths == 2:
                # CALCULATE FW at 25% HEIGHT
                h = ticket['histogram_h']
                tt = numpy.where(h>=max(h)*0.25)
                if h[tt].size > 1:
                    binSize = ticket['bin_h_center'][1]-ticket['bin_h_center'][0]
                    ticket['fw25%m_h'] = binSize*(tt[0][-1]-tt[0][0])
                else:
                    ticket["fw25%m_h"] = None

                h = ticket['histogram_v']
                tt = numpy.where(h>=max(h)*0.25)
                if h[tt].size > 1:
                    binSize = ticket['bin_v_center'][1]-ticket['bin_v_center'][0]
                    ticket['fw25%m_v'] = binSize*(tt[0][-1]-tt[0][0])
                else:
                    ticket["fw25%m_v"] = None

                # CALCULATE FW at 75% HEIGHT
                h = ticket['histogram_h']
                tt = numpy.where(h>=max(h)*0.75)
                if h[tt].size > 1:
                    binSize = ticket['bin_h_center'][1]-ticket['bin_h_center'][0]
                    ticket['fw75%m_h'] = binSize*(tt[0][-1]-tt[0][0])
                else:
                    ticket["fw75%m_h"] = None

                h = ticket['histogram_v']
                tt = numpy.where(h>=max(h)*0.75)
                if h[tt].size > 1:
                    binSize = ticket['bin_v_center'][1]-ticket['bin_v_center'][0]
                    ticket['fw75%m_v'] = binSize*(tt[0][-1]-tt[0][0])
                else:
                    ticket["fw75%m_v"] = None

        return ticket

    def calculate_hew_x(self, nolost=0, bins=100):
        """
        Calculate HEW (Half Energy Width) for the Horizontal angle (column 4)
        Parameters
        ----------

        nbins : int, optional
            number of bins of the histogram.

        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays),
            * 2=use only lost rays.

        Returns
        -------
            float
                The hew value (in radians).
        """
        xp = self.get_column(4, nolost=nolost)
        w = self.get_column(23, nolost=nolost)
        h_x, bins_x = numpy.histogram(numpy.abs(xp - numpy.average(xp, weights=w)), bins=bins, weights=w)
        bin_center = bins_x[:-1] + (bins_x[1] - bins_x[0]) * 0.5
        cdf_x = numpy.cumsum(h_x)
        cdf_x /= cdf_x.max()
        hew_x = 2 * float(bin_center[numpy.argwhere(cdf_x > 0.5)][0])
        return hew_x

    def calculate_hew_z(self, nolost=0, bins=100):
        """
        Calculate HEW (Half Energy Width) for the Vertical angle (column 6)
        Parameters
        ----------

        nbins : int, optional
            number of bins of the histogram.

        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays),
            * 2=use only lost rays.

        Returns
        -------
            float
                The hew value (in radians).
        """
        zp = self.get_column(6, nolost=nolost)
        w = self.get_column(23, nolost=nolost)
        h_z, bins_z = numpy.histogram(numpy.abs(zp - numpy.average(zp, weights=w)), bins=bins, weights=w)
        bin_center = bins_z[:-1] + (bins_z[1] - bins_z[0]) * 0.5
        cdf_z = numpy.cumsum(h_z)
        cdf_z /= cdf_z.max()
        hew_z = 2 * float(bin_center[numpy.argwhere(cdf_z > 0.5)][0])
        return hew_z

    def calculate_hew(self, nolost=0, bins=100):
        """
        Calculate HEW (Half Energy Width) for the Horizontal and Vertical angles (columns 4 and 6)
        Parameters
        ----------

        nbins : int, optional
            number of bins of the histogram.

        nolost : int, optional
            * 0=use all rays,
            * 1=use only good rays (non-lost rays),
            * 2=use only lost rays.

        Returns
        -------
            tuple
                The hew values (in radians).
        """
        return self.calculate_hew_x(nolost=nolost, bins=bins), self.calculate_hew_z(nolost=nolost, bins=bins)
    #
    # setters
    #
    def set_column(self, column, value):
        """
        Sets a given array in a given column number.

        Parameters
        ----------
        column : int
            The column number.

        value : numpy array (or a float or int scalar)
            The values to be set.

        """
        self.rays[:,column-1] = value

    def set_photon_energy_eV(self, energy_eV):
        """
        Sets photon energies from a given array.

        Parameters
        ----------

        value : numpy array (or a float or int scalar)
            The values of the photon energies in eV.

        """
        self.rays[:,10] = energy_eV * A2EV

    def set_photon_wavelength(self,wavelength):
        """
        Sets photon wavelengths from a given array.

        Parameters
        ----------

        value : numpy array (or a float or int scalar)
            The values of the wavelengths in m.

        """
        self.rays[:,10] =  2*numpy.pi/(wavelength * 1e2)

    def set_jones(self, J, e_S=None, e_P=None, use_standard=0):
        """
        Sets the electric fields from a Jones vector. See set_jones_components().

        Parameters
        ----------
        J : numpy array
            The Jones vectors, shape (nrays, 2).
        e_S, e_P : numpy arrays, optional
            The directions of the sigma and pi components, shape (nrays, 3).
        use_standard : int, optional
            0=SHADOW convention (default), 1=standard convention.
        """
        if self.Nstored != J.shape[0]:
            raise Exception("Incompatible dimension of J vector: it is (%d,%d), it must be (%d,2)" %
                            (J.shape[0], J.shape[1], self.Nstored))

        j0 = J[:, 0]
        j1 = J[:, 1]
        self.set_jones_components(j0, j1, e_S=e_S, e_P=e_P, use_standard=use_standard)

    def calculate_jones_scattering(self, v_out, r_SS, r_PP, r_SP=0.0, r_PS=0.0, use_standard=1, sigma_axis=None):
        """
        Jones calculus of the scattering (reflection, diffraction) of the rays of this beam (the incident beam,
        with directions in columns 4-6) into the directions v_out.

        The incident field is projected onto the sigma and pi directions of the scattering plane (spanned by the
        incident and scattered directions), the Jones matrix J = [[r_SS, r_SP], [r_PS, r_PP]] is applied, and the
        result is expressed along the sigma and pi directions of the scattered rays. All in the SHADOW convention
        (u_pi = u_sigma x direction).

        Parameters
        ----------
        v_out : numpy array, shape (nrays, 3)
            The directions of the scattered rays.
        r_SS, r_PP : complex or numpy array (nrays)
            The complex amplitudes (reflection, diffraction or transmission) for the sigma and pi polarizations.
        r_SP, r_PS : complex or numpy array (nrays), optional
            The off-diagonal elements of the Jones matrix (zero for charge scattering).
        use_standard : int, optional
            Convention of the Jones matrix elements given in input: 1 (default) standard convention, converted with
            jones_matrix_standard_to_shadow() (only r_SP and r_PS change sign); 0 SHADOW convention.
        sigma_axis : numpy array, shape (nrays, 3), optional
            The sigma direction of the plane where the Jones matrix is defined. If None (default), it is the normal to
            the scattering plane, v_in x v_out. It must be given for the transmitted (forward-diffracted) beam of a
            crystal, where v_out = v_in but the sigma and pi amplitudes refer to the diffraction plane (k0, kh),
            e.g., sigma_axis = v_in x H, with H the diffraction vector.

        Returns
        -------
        tuple
            (j0, j1, e_S, e_P): the Jones vector of the scattered rays (SHADOW convention) and the sigma and pi
            directions (nrays, 3) of the scattered rays. Use set_jones_components(j0, j1, e_S=e_S, e_P=e_P) to
            store them in the beam of the scattered rays.
        """
        v_in = self.get_columns([4, 5, 6]).T
        e_S, e_P = self.get_efield_directions()

        if sigma_axis is not None:
            axis = vector_norm(numpy.array(sigma_axis, dtype=float))
        else:
            # sigma direction of the scattering plane; in forward scattering (v_out ~ v_in) the plane is undefined
            # and the incident sigma direction is kept (R = identity)
            axis = vector_cross(v_in, v_out)
            mod_axis = vector_modulus(axis)
            forward = mod_axis < 1e-8
            axis[~forward] /= mod_axis[~forward, numpy.newaxis]
            axis[forward] = e_S[forward]

        es_S = axis                                  # sigma, pi of the scattering plane, incident ray
        es_P = vector_norm(vector_cross(es_S, v_in))
        ee_S = axis                                  # sigma, pi of the scattering plane, scattered ray
        ee_P = vector_norm(vector_cross(ee_S, v_out))

        J00, J01, J10, J11 = r_SS, r_SP, r_PS, r_PP
        if use_standard:
            J00, J01, J10, J11 = self.jones_matrix_standard_to_shadow(J00, J01, J10, J11)

        # passive rotation R: projection of the incident field onto the scattering-plane basis
        R00 = vector_dot(es_S, e_S)
        R01 = vector_dot(es_S, e_P)
        R10 = vector_dot(es_P, e_S)
        R11 = vector_dot(es_P, e_P)

        j0_in, j1_in = self.get_jones_components()
        j0 = (J00 * R00 + J01 * R10) * j0_in + (J00 * R01 + J01 * R11) * j1_in
        j1 = (J10 * R00 + J11 * R10) * j0_in + (J10 * R01 + J11 * R11) * j1_in
        return j0, j1, ee_S, ee_P

    def set_jones_components(self, j0, j1, e_S=None, e_P=None, use_standard=0):
        """
        Sets the electric fields (columns 7-9, 14-18) from the components of the Jones vector.

        Parameters
        ----------
        j0, j1 : numpy arrays
            The complex components of the Jones vector, shape (nrays).
        e_S, e_P : numpy arrays, optional
            The directions of the sigma and pi components, shape (nrays, 3). If None, they are calculated
            with get_efield_directions(). e_P must be e_S x v (SHADOW convention).
        use_standard : int, optional
            * 0 (default): (j0, j1) are in the SHADOW convention, i.e., along (e_S, e_P).
            * 1: (j0, j1) are in the standard convention, i.e., along (e_S, -e_P). See get_jones_components().
        """
        if self.Nstored != j0.size:
            raise Exception("Incompatible dimension of j0 vector: it is %d, it must be %d" %
                            (j0.size, self.Nstored))

        if use_standard: j1 = -j1

        if e_S is None or e_P is None:
            ee_S, ee_P = self.get_efield_directions()
            if e_S is None: e_S = ee_S
            if e_P is None: e_P = ee_P

        E_S = vector_multiply_scalar(e_S, numpy.abs(j0))
        E_P = vector_multiply_scalar(e_P, numpy.abs(j1))

        self.set_column( 7, E_S[:, 0])
        self.set_column( 8, E_S[:, 1])
        self.set_column( 9, E_S[:, 2])
        self.set_column(16, E_P[:, 0])
        self.set_column(17, E_P[:, 1])
        self.set_column(18, E_P[:, 2])
        self.set_column(14, numpy.angle(j0))
        self.set_column(15, numpy.angle(j1))

    #
    # info
    #
    def info(self):
        """
        Returns string containing some information of the beam (min, max, center, stDev) for
        several columns (1:6,26). It also gives the mean photon energy and intensity.

        Returns
        -------
        str
            The text.

        """
        try:
            txt = "col   name         min         max      center       stDev\n"
            for col in [1,2,3,4,5,6,26]:
                val = self.get_column(column=col,nolost=True)
                txt += "%3d  %5s  %10g  %10g  %10g  %10g\n" % \
                  (col, self.column_short_names()[col-1], val.min(), val.max(), val.mean(), val.std())
            txt += "\n"
            txt += "Number of rays: %d \n"%(self.get_number_of_rays())
            txt += "Number of good rays: %d \n"%(self.get_number_of_rays(nolost=1))
            txt += "Number of lost rays: %d \n"%(self.get_number_of_rays(nolost=2))
            txt += "Mean energy: %f eV\n"%(self.get_photon_energy_eV().mean() )
            if self.get_photon_energy_eV().mean() != 0.0:
                txt += "Mean wavelength: %f A\n"%(1e10 * self.get_photon_wavelength().mean() )
            txt += "Intensity (total): %f \n"%( self.get_intensity(nolost=1,polarization=0) )
            txt += "Intensity (s-pol): %f \n" % (self.get_intensity(nolost=1,polarization=1))
            txt += "Intensity (p-pol): %f \n" % (self.get_intensity(nolost=1,polarization=2))
        except:
            txt = ""
        return txt

    #
    # propagation / movements
    #
    def retrace(self, dist, resetY=False):
        """
        Propagates a beam at a given distance (in vacuum).

        Parameters
        ----------
        dist : float
            The distance to be re-traced.

        resetY : boolean, optional
            If True, reset all Y values to zero (which physically is like calculating the
            beam intersections with a plane perpendicular to the optical axis)

        """
        a0 = self.rays
        try:
            tof = (-a0[:,1] + dist)/a0[:,4]
            self.rays[:,0] += tof * self.rays[:,3]
            self.rays[:,1] += tof * self.rays[:,4]
            self.rays[:,2] += tof * self.rays[:,5]

            if resetY:
                self.rays[:,1] = 0.0
            #
            # TODO: modify optical path
            #
            self.rays[:,12] += tof
        except AttributeError:
            print ('shadow4.S4Beam.retrace: No rays')

    def translation(self, qdist1):
        """
        Translates spatially a beam by a given vector.

        Parameters
        ----------
        qdist1 : 3 elements list or tuple
            The distances to translate the X,Y and Z components.

        """
        if numpy.array(qdist1).size != 3:
            raise Exception("Input must be a vector [x,y,z]")

        self.rays[:,0] += qdist1[0]
        self.rays[:,1] += qdist1[1]
        self.rays[:,2] += qdist1[2]
        #
        # TODO: update optical path and may be phases of electric vectors
        #


    def rotate(self, theta, axis=1, rad=True):
        """
        Rotates a beam by a given angle along a given axis.

        Parameters
        ----------
        theta: float
            the rotation angle radians (of degress if rad=False).

        axis: int
            The axis number (Shadow's column) for the rotation (i.e, 1:x (default), 2:y, 3:z)

        rad: boolean, optional
            set False if theta is given in degrees.

        """
        if rad:
            theta1 = theta
        else:
            theta1 = theta * numpy.pi / 180

        a1 = self.rays.copy()

        if axis == 1:
            torot = [2,3]
        elif axis == 2:
            torot = [1,3]
        elif axis == 3:
            torot = [1,2]


        costh = numpy.cos(theta1)
        sinth = numpy.sin(theta1)

        tstart = numpy.array([1,4,7,16])

        for i in range(len(tstart)):

            newaxis = axis + tstart[i] - 1
            newaxisi = newaxis - 1
            newtorot = torot + tstart[i] - 1
            newtoroti = newtorot - 1

            self.rays[:,newtoroti[0]] =  a1[:,newtoroti[0]] * costh + a1[:,newtoroti[1]] * sinth
            self.rays[:,newtoroti[1]] = -a1[:,newtoroti[0]] * sinth + a1[:,newtoroti[1]] * costh
            self.rays[:,newaxisi]     =  a1[:,newaxisi]

    def change_to_image_reference_system(self, theta, T_IMAGE, rad=True,
                                         refraction_index=1.0,
                                         apply_attenuation=0,
                                         linear_attenuation_coefficient=0.0, # in SI, i.e. m^-1
                                         ):
        """
        Implements the propagation from the mirror reference frame to the screen (image) reference.
        Mimics IMREF and IMAGE1 subrutines in shadow3

        Parameters
        ----------
        theta: float
            the grazing angle in rad (default) or deg (if deg=False).
        T_IMAGE: float
            the distance o.e. to image in m.
        rad: boolean, optional
            set False if theta is given in degrees.
        refraction_index : float
            Define the real part of the refraction index.
        apply_attenuation : int, optional
            A flag to indicate that attenuation must be applied (using linear_attenuation_coefficient).
        linear_attenuation_coefficient : float or numpy array
            The attenuation coefficient in m^(-1).
        """
        if rad:
            theta1 = theta
        else:
            theta1 = theta * numpy.pi / 180

        T_REFLECTION = numpy.pi / 2 - theta1

        a1 = self.rays.copy()

        nrays = self.rays.shape[0]
        UXIM_x = numpy.ones(nrays)
        UXIM_y = numpy.zeros(nrays)
        UXIM_z = numpy.zeros(nrays)

        VZIM_x = numpy.zeros(nrays)
        VZIM_y = numpy.zeros(nrays) - numpy.cos(T_REFLECTION)
        VZIM_z = numpy.zeros(nrays) + numpy.sin(T_REFLECTION)

        VNIMAG_x = numpy.zeros(nrays)
        VNIMAG_y = numpy.zeros(nrays) + numpy.sin(T_REFLECTION)
        VNIMAG_z = numpy.zeros(nrays) + numpy.cos(T_REFLECTION)

        ABOVE = T_IMAGE - a1[:,0] * VNIMAG_x - a1[:,1] * VNIMAG_y - a1[:,2] * VNIMAG_z
        BELOW = VNIMAG_x * a1[:,3] + VNIMAG_y * a1[:,4] + VNIMAG_z * a1[:,5]

        DIST = ABOVE / BELOW

        failure = numpy.argwhere(BELOW == 0)
        if len(failure) > 0:
            a1[failure, 9] = -3.0e-6

        # ! ** Computes now the intersections onto TRUE image plane.
        a1[:, 0]  +=   DIST * a1[:, 3]
        a1[:, 1]  +=   DIST * a1[:, 4]
        a1[:, 2]  +=   DIST * a1[:, 5]

        #!  ** Rotate now the results in the STAR (or TRUE image) reference plane.
        #!  ** Computes the projection of P_MIR onto the image plane versors.
        RIMCEN_x = VNIMAG_x * T_IMAGE
        RIMCEN_y = VNIMAG_y * T_IMAGE
        RIMCEN_z = VNIMAG_z * T_IMAGE

        a1[:, 0]  -=   RIMCEN_x
        a1[:, 1]  -=   RIMCEN_y
        a1[:, 2]  -=   RIMCEN_z

        #! ** Computes now the new vectors for the beam in the U,V,N ref.
        for i in [1,4,7,16]: # position, direction, Es, Ep
            # dot product
            self.rays[:, i - 1 + 0] = a1[:, i - 1 + 0] * UXIM_x   + a1[:, i - 1 + 1] * UXIM_y   + a1[:, i - 1 + 2] * UXIM_z
            self.rays[:, i - 1 + 1] = a1[:, i - 1 + 0] * VNIMAG_x + a1[:, i - 1 + 1] * VNIMAG_y + a1[:, i - 1 + 2] * VNIMAG_z
            self.rays[:, i - 1 + 2] = a1[:, i - 1 + 0] * VZIM_x   + a1[:, i - 1 + 1] * VZIM_y   + a1[:, i - 1 + 2] * VZIM_z

        # optical path col 13
        self.rays[:, 12] += numpy.abs(DIST) * refraction_index

        if apply_attenuation:
            att1 = numpy.sqrt(numpy.exp(-numpy.abs(DIST) * linear_attenuation_coefficient))
            self.apply_attenuation(att1)

    @classmethod
    def get_UVW(self, X_ROT=0, Y_ROT=0, Z_ROT=0): # in radians!!
        """
        returns the rotation matrix given resulting from sequential rotations around the 3 axes X,Y,Z [todo: verify the order]

        Parameters
        ----------
        X_ROT : float
            rotation angle in rad around the X axis.

        Y_ROT : float
            rotation angle in rad around the Y axis.

        Z_ROT : float
            rotation angle in rad around the Z axis.

        Returns
        -------
        tuple
            the 9 matrix elements.

        """
        COSX =  numpy.cos(X_ROT)
        SINX = -numpy.sin(X_ROT)
        COSY =  numpy.cos(Y_ROT)
        SINY = -numpy.sin(Y_ROT)
        COSZ =  numpy.cos(Z_ROT)
        SINZ = -numpy.sin(Z_ROT)
        # ! C
        # ! C Computes the rotation matrix coefficients
        # ! C
        U_MIR_1 =  COSZ * COSY
        V_MIR_1 =  COSZ * SINX * SINY - SINZ * COSX
        W_MIR_1 =  COSZ * SINY * COSX + SINZ * SINX
        U_MIR_2 =  SINZ * COSY
        V_MIR_2 =  SINZ * SINX * SINY + COSZ * COSX
        W_MIR_2 =  SINZ * SINY * COSX - SINX * COSZ
        U_MIR_3 = -SINY
        V_MIR_3 =  COSY * SINX
        W_MIR_3 =  COSY * COSX

        return U_MIR_1, U_MIR_2, U_MIR_3,\
               V_MIR_1, V_MIR_2, V_MIR_3,\
               W_MIR_1, W_MIR_2, W_MIR_3,

    def rot_for(self, OFFX=0, OFFY=0, OFFZ=0, X_ROT=0, Y_ROT=0, Z_ROT=0):
        """
        Applies the roto-translation of the optical movement movements to the beam.

        Parameters
        ----------
        OFFX : float
            translation distance in m along the X axis.

        OFFY : float
            translation distance in m along the Y axis.

        OFFZ : float
            translation distance in m along the Z axis.

        X_ROT : float
            rotation angle in rad around the X axis.

        Y_ROT : float
            rotation angle in rad around the Y axis.

        Z_ROT : float
            rotation angle in rad around the Z axis.

        """
        # ! C+++
        # ! C	SUBROUTINE	ROT_FOR
        # ! C
        # ! C	PURPOSE		Applies the roto-translation of the mirror movements
        # ! C			to the beam. This allows a complete decoupling of the system.
        # ! C
        # ! C	ARGUMENT	[ I ]	RAY	: the beam, as computed by RESTART.
        # ! C			    [ O ] 	RAY	: the beam, as seen by a MOVED mirror.
        # ! C
        # ! C---
        P_IN_1 = self.rays[:, 1-1].copy()
        P_IN_2 = self.rays[:, 2-1].copy()
        P_IN_3 = self.rays[:, 3-1].copy()
        V_IN_1 = self.rays[:, 4-1].copy()
        V_IN_2 = self.rays[:, 5-1].copy()
        V_IN_3 = self.rays[:, 6-1].copy()
        A_IN_1 = self.rays[:, 7-1].copy()
        A_IN_2 = self.rays[:, 8-1].copy()
        A_IN_3 = self.rays[:, 9-1].copy()

        # the P component is not implemented in shadow3. Buggy there?
        AP_IN_1 = self.rays[:, 16-1].copy()
        AP_IN_2 = self.rays[:, 17-1].copy()
        AP_IN_3 = self.rays[:, 18-1].copy()

        U_MIR_1, U_MIR_2, U_MIR_3, V_MIR_1, V_MIR_2, V_MIR_3, W_MIR_1, W_MIR_2, W_MIR_3 = \
            self.get_UVW(X_ROT=X_ROT, Y_ROT=Y_ROT, Z_ROT=Z_ROT)

        P_OUT_1 = (P_IN_1 - OFFX) * U_MIR_1 + (P_IN_2 - OFFY) * U_MIR_2 + (P_IN_3 - OFFZ) * U_MIR_3

        P_OUT_2 = (P_IN_1 - OFFX) * V_MIR_1 + (P_IN_2 - OFFY) * V_MIR_2 + (P_IN_3 - OFFZ) * V_MIR_3

        P_OUT_3 = (P_IN_1 - OFFX) * W_MIR_1 + (P_IN_2 - OFFY) * W_MIR_2 + (P_IN_3 - OFFZ) * W_MIR_3

        V_OUT_1 = V_IN_1 * U_MIR_1 + V_IN_2 * U_MIR_2 + V_IN_3 * U_MIR_3

        V_OUT_2 = V_IN_1 * V_MIR_1 + V_IN_2 * V_MIR_2 + V_IN_3 * V_MIR_3

        V_OUT_3 = V_IN_1 * W_MIR_1 + V_IN_2 * W_MIR_2 + V_IN_3 * W_MIR_3

        A_OUT_1 = A_IN_1 * U_MIR_1 + A_IN_2 * U_MIR_2 + A_IN_3 * U_MIR_3
        AP_OUT_1 = AP_IN_1 * U_MIR_1 + AP_IN_2 * U_MIR_2 + AP_IN_3 * U_MIR_3

        A_OUT_2 = A_IN_1 * V_MIR_1 + A_IN_2 * V_MIR_2 + A_IN_3 * V_MIR_3
        AP_OUT_2 = AP_IN_1 * V_MIR_1 + AP_IN_2 * V_MIR_2 + AP_IN_3 * V_MIR_3

        A_OUT_3 = A_IN_1 * W_MIR_1 + A_IN_2 * W_MIR_2 + A_IN_3 * W_MIR_3
        AP_OUT_3 = AP_IN_1 * W_MIR_1 + AP_IN_2 * W_MIR_2 + AP_IN_3 * W_MIR_3

        self.rays[:, 1-1 ] = P_OUT_1
        self.rays[:, 2-1 ] = P_OUT_2
        self.rays[:, 3-1 ] = P_OUT_3
        self.rays[:, 4-1 ] = V_OUT_1
        self.rays[:, 5-1 ] = V_OUT_2
        self.rays[:, 6-1 ] = V_OUT_3
        self.rays[:, 7-1 ] = A_OUT_1
        self.rays[:, 8-1 ] = A_OUT_2
        self.rays[:, 9-1 ] = A_OUT_3
        self.rays[:, 16-1] = AP_OUT_1
        self.rays[:, 17-1] = AP_OUT_2
        self.rays[:, 18-1] = AP_OUT_3

    def rot_back(self, OFFX=0, OFFY=0, OFFZ=0, X_ROT=0, Y_ROT=0, Z_ROT=0):
        """
        Applies the roto-translation of the optical movement movements to the beam.
        This will bring back the beam in the normal optical-element frame.


        Parameters
        ----------
        OFFX : float
            translation distance in m along the X axis.

        OFFY : float
            translation distance in m along the Y axis.

        OFFZ : float
            translation distance in m along the Z axis.

        X_ROT : float
            rotation angle in rad around the X axis.

        Y_ROT : float
            rotation angle in rad around the Y axis.

        Z_ROT : float
            rotation angle in rad around the Z axis.


        """
        # ! C+++
        # ! C	SUBROUTINE	ROT_BACK
        # ! C
        # ! C	PURPOSE		Applies the roto-translation of the mirror movements
        # ! C			to the beam. This will bring bak the beam in the normal MIRROR frame.
        # ! C
        # ! C	ARGUMENT	[ I ]	RAY	: the beam, as computed by MIRROR.
        # ! C               [ O ] 	RAY	: the beam, as seen back in the mirror refernece frame.
        # ! C
        # ! C---
        P_IN_1  = self.rays[:, 1-1 ].copy()
        P_IN_2  = self.rays[:, 2-1 ].copy()
        P_IN_3  = self.rays[:, 3-1 ].copy()
        V_IN_1  = self.rays[:, 4-1 ].copy()
        V_IN_2  = self.rays[:, 5-1 ].copy()
        V_IN_3  = self.rays[:, 6-1 ].copy()
        A_IN_1  = self.rays[:, 7-1 ].copy()
        A_IN_2  = self.rays[:, 8-1 ].copy()
        A_IN_3  = self.rays[:, 9-1 ].copy()
        AP_IN_1 = self.rays[:, 16-1].copy()
        AP_IN_2 = self.rays[:, 17-1].copy()
        AP_IN_3 = self.rays[:, 18-1].copy()


        U_MIR_1, U_MIR_2, U_MIR_3, V_MIR_1, V_MIR_2, V_MIR_3, W_MIR_1, W_MIR_2, W_MIR_3 = \
            self.get_UVW(X_ROT=X_ROT, Y_ROT=Y_ROT, Z_ROT=Z_ROT)

        P_OUT_1 = P_IN_1 * U_MIR_1 + P_IN_2 * V_MIR_1 + P_IN_3 * W_MIR_1 + OFFX

        P_OUT_2 = P_IN_1 * U_MIR_2 + P_IN_2 * V_MIR_2 + P_IN_3 * W_MIR_2 + OFFY

        P_OUT_3 = P_IN_1 * U_MIR_3 + P_IN_2 * V_MIR_3 + P_IN_3 * W_MIR_3 + OFFZ

        V_OUT_1 = V_IN_1 * U_MIR_1 + V_IN_2 * V_MIR_1 + V_IN_3 * W_MIR_1

        V_OUT_2 = V_IN_1 * U_MIR_2 + V_IN_2 * V_MIR_2 + V_IN_3 * W_MIR_2

        V_OUT_3 = V_IN_1 * U_MIR_3 + V_IN_2 * V_MIR_3 + V_IN_3 * W_MIR_3

        A_OUT_1 = A_IN_1 * U_MIR_1 + A_IN_2 * V_MIR_1 + A_IN_3 * W_MIR_1
        AP_OUT_1 = AP_IN_1 * U_MIR_1 + AP_IN_2 * V_MIR_1 + AP_IN_3 * W_MIR_1

        A_OUT_2 = A_IN_1 * U_MIR_2 + A_IN_2 * V_MIR_2 + A_IN_3 * W_MIR_2
        AP_OUT_2 = AP_IN_1 * U_MIR_2 + AP_IN_2 * V_MIR_2 + AP_IN_3 * W_MIR_2

        A_OUT_3 = A_IN_1 * U_MIR_3 + A_IN_2 * V_MIR_3 + A_IN_3 * W_MIR_3
        AP_OUT_3 = AP_IN_1 * U_MIR_3 + AP_IN_2 * V_MIR_3 + AP_IN_3 * W_MIR_3

        self.rays[:, 1-1 ] = P_OUT_1
        self.rays[:, 2-1 ] = P_OUT_2
        self.rays[:, 3-1 ] = P_OUT_3
        self.rays[:, 4-1 ] = V_OUT_1
        self.rays[:, 5-1 ] = V_OUT_2
        self.rays[:, 6-1 ] = V_OUT_3
        self.rays[:, 7-1 ] = A_OUT_1
        self.rays[:, 8-1 ] = A_OUT_2
        self.rays[:, 9-1 ] = A_OUT_3
        self.rays[:, 16-1] = AP_OUT_1
        self.rays[:, 17-1] = AP_OUT_2
        self.rays[:, 18-1] = AP_OUT_3

    def focnew_coeffs(self, nolost=1, mode=0, center=[0.0, 0.0]):
        """
        This is used by the "focnew" tool. Calculate 6 CHI-Square coefficients for the beam array referred to a
        given origin, in the directions X, Z and combined X-Z. For the X direction we define d = Vy/Vx. The 6
        coefficients are: <d**2>, <x d>, <x**2>, <x>**2, <x><d>, <d>**2.

        Parameters
        ----------
        nolost : int, optional
            * 0=uses all rays,
            * 1=uses only good rays (non-lost rays),
            * 2=uses only lost rays.
        mode : int, optional
            A flag to define the center:
            * 0 = center at origin,
            * 1 = Center at barycenter (coordinate mean),
            * 2 = External center.
        center : list or tuple, optional
            The (x,z) coordinates of the center. Used if mode=2.

        Returns
        -------
        tuple
            (AX, AZ, AT) The 6 coefficients for the durections X, Z, and average X+Z.
        """
        ray = self.get_rays(nolost=nolost).T
        N = ray.shape[1]

        if mode == 0:
            x_mean = 0
            z_mean = 0
        elif mode == 1:
            x_mean = ray[0, :].mean()
            z_mean = ray[2, :].mean()
        elif mode == 2:
            x_mean = center[0]
            z_mean = center[1]

        # for col3=Z
        AZ = numpy.zeros(6)
        DVECTOR = ray[5, :] / ray[4, :]      # d = Vz / Vy
        AZ[0] = (DVECTOR ** 2).sum()         # <d^2>
        AZ[1] = ( (ray[2, :] - z_mean) * DVECTOR).sum()  # <d z>
        AZ[2] = ( (ray[2, :] - z_mean) ** 2).sum()       # <z^2>
        AZ[3] = ( (ray[2, :] - z_mean) ).sum()            # <z>
        AZ[5] = DVECTOR.sum()                # <d>

        AZ[0] = AZ[0] / N
        AZ[1] = AZ[1] / N
        AZ[2] = AZ[2] / N
        AZ[3] = AZ[3] / N
        AZ[5] = AZ[5] / N

        AZ[4] = AZ[5] * AZ[3]  # <z><d>
        AZ[3] = AZ[3] ** 2     # <z>^2
        AZ[5] = AZ[5] ** 2     # <d>^2

        # for col1=X
        AX = numpy.zeros(6)
        DVECTOR = ray[3, :] / ray[4, :]
        AX[0] = (DVECTOR ** 2).sum()
        AX[1] = ( (ray[0, :]- x_mean)  * DVECTOR).sum()
        AX[2] = ( (ray[0, :]- x_mean)  ** 2).sum()
        AX[3] = ( (ray[0, :]- x_mean) ).sum()
        AX[5] = DVECTOR.sum()

        AX[0] = AX[0] / N
        AX[1] = AX[1] / N
        AX[2] = AX[2] / N
        AX[3] = AX[3] / N
        AX[5] = AX[5] / N

        AX[4] = AX[5] * AX[3]
        AX[3] = AX[3] ** 2
        AX[5] = AX[5] ** 2

        # for T
        AT = numpy.zeros(6)
        AT[0] = AX[0] + AZ[0]
        AT[1] = AX[1] + AZ[1]
        AT[2] = AX[2] + AZ[2]
        AT[3] = AX[3] + AZ[3]
        AT[4] = AX[4] + AZ[4]
        AT[5] = AX[5] + AZ[5]

        return AX, AZ, AT

    #
    # crop & boundaries
    #
    def crop_rectangle(self, x_col, x_min, x_max, y_col, y_min, y_max, negative=False, flag_lost_value=-1):
        """
        Crops the beam to a rectangle along the axes x_col and y_col.

        Parameters
        ----------
        x_col : int
            column 1 of the cropping surface.

        x_min : float
            minimum for x_col.

        x_max : float
            maximum for x_col.

        y_col : int
            column 2 of the cropping surface.

        y_min : float
            minimum for y_col.

        y_max : float
            maximum for y_col.

        negative : boolean, optional
            makes the negative (i.e. obstruction instead of aperture).

        flag_lost_value : float, optional
            the value to be assigned to the flagged bad rays.

        """
        x = self.get_column(x_col)
        y = self.get_column(y_col)
        flag = self.get_column(10)        # numpy.array(a3.getshonecol(10))

        TESTX = (x - x_min) * (x_max - x)
        TESTY = (y - y_min) * (y_max - y)

        indices_out = numpy.where(numpy.logical_or(TESTX < 0.0, TESTY < 0.0))

        if negative:
            window = numpy.zeros_like(flag)
            if len(indices_out) > 0: window[indices_out] = 1
        else:
            window = numpy.ones_like(flag)
            if len(indices_out) > 0: window[indices_out] = 0

        flag[window < 1] = flag_lost_value
        self.rays[:, 9] = flag

        return window

    def crop_ellipse(self, x_col, a1, a2, y_col, b1, b2, negative=False, flag_lost_value=-1):
        """
        Crops the beam to an ellipse along the axes x_col and y_col.

        Parameters
        ----------
        x_col : int
            column 1 of the cropping surface.

        a1 : float
            minimum for x_col.

        a2 : float
            maximum for x_col.

        y_col : int
            column 2 of the cropping surface.

        b1 : float
            minimum for y_col.

        b2 : float
            maximum for y_col.

        negative : boolean, optional
            makes the negative (i.e. obstruction instead of aperture).

        flag_lost_value : float, optional
            the value to be assigned to the flagged bad rays.

        """
        x =   self.get_column(x_col)
        y = self.get_column(y_col)
        flag = self.get_column(10)

        a0 = 0.5 * (a1 + a2)
        b0 = 0.5 * (b1 + b2)
        a11 = a2 - a1
        b11 = b2 - b1

        TESTX = (x - a0) ** 2 / (a11 / 2) ** 2 + (y - b0) ** 2 / (b11 / 2) ** 2 - 1.0
        TESTX = - TESTX
        TESTY = TESTX
        indices_out = numpy.where(numpy.logical_or(TESTX < 0.0, TESTY < 0.0))

        if negative:
            window = numpy.zeros_like(flag)
            if len(indices_out) > 0: window[indices_out] = 1
        else:
            window = numpy.ones_like(flag)
            if len(indices_out) > 0: window[indices_out] = 0

        flag[window < 1] = flag_lost_value
        self.rays[:, 9] = flag

        return window

    def crop_ellipse_with_hole(self, x_col, a1, a2, a3, a4,
                                    y_col, b1, b2, b3, b4, negative=False, flag_lost_value=-1):
        """
        Crops the beam to an elliptical annulus along the axes x_col and y_col.

        Parameters
        ----------
        x_col : int
            column 1 of the cropping surface.

        a1 : float
            inner ellipse minimum for x_col.

        a2 : float
            inner ellipse maximum for x_col.

        a3 : float
            outer ellipse minimum for x_col.

        a4 : float
            outer ellipse maximum for x_col.

        y_col : int
            column 2 of the cropping surface.

        b1 : float
            inner ellipse minimum for y_col.

        b2 : float
            inner ellipse maximum for y_col.

        b3 : float
            outer ellipse minimum for y_col.

        b4 : float
            outer ellipse maximum for y_col.

        negative : boolean, optional
            makes the negative (i.e. obstruction instead of aperture).

        flag_lost_value : float, optional
            the value to be asigned to the flagged bad rays.

        """
        x =   self.get_column(x_col)
        y = self.get_column(y_col)
        flag = self.get_column(10)

        a0 = 0.5 * (a1 + a2)
        b0 = 0.5 * (b1 + b2)
        a11 = a2 - a1
        b11 = b2 - b1

        A0 = 0.5 * (a3 + a4)
        B0 = 0.5 * (b3 + b4)
        A11 = a4 - a3
        B11 = b4 - b3

        TESTX = (x - A0) ** 2 / (A11 / 2) ** 2 + (y - B0) ** 2 / (B11 / 2) ** 2 - 1.0
        TESTX = - TESTX
        TESTY = (x - a0) ** 2 / (a11 / 2) ** 2 + (y - b0) ** 2 / (b11 / 2) ** 2 - 1.0
        indices_out = numpy.where(numpy.logical_or(TESTX < 0.0, TESTY < 0.0))

        if negative:
            window = numpy.zeros_like(flag)
            if len(indices_out) > 0: window[indices_out] = 1
        else:
            window = numpy.ones_like(flag)
            if len(indices_out) > 0: window[indices_out] = 0

        flag[window < 1] = flag_lost_value
        self.rays[:, 9] = flag

        return window


    def apply_boundaries_syned(self, syned_boundary_object, flag_lost_value=-1):
        """
        Crops the beam to a shape defined in a syned object.

        Parameters
        ----------
        syned_boundary_object : instance of syned.beamline.shape.Shape
            The cropping shape.


        flag_lost_value : float, optional
            the value to be assigned to the flagged bad rays.

        See Also
        --------
        syned.beamline.shape.Shape

        --
        """
        if isinstance(syned_boundary_object, type(None)):
            return
        elif isinstance(syned_boundary_object, Rectangle):
            x_left, x_right, y_bottom, y_top = syned_boundary_object.get_boundaries()
            self.crop_rectangle(1, x_left, x_right, 2, y_bottom, y_top, flag_lost_value=flag_lost_value)
        elif isinstance(syned_boundary_object, Ellipse):
            a_axis_min, a_axis_max, b_axis_min, b_axis_max = syned_boundary_object.get_boundaries()
            self.crop_ellipse(1, a_axis_min, a_axis_max, 2, b_axis_min, b_axis_max, flag_lost_value=flag_lost_value)
        elif isinstance(syned_boundary_object, Circle):
            radius, x_center, y_center = syned_boundary_object.get_boundaries()

            a_axis_min = x_center - radius
            a_axis_max = x_center + radius
            b_axis_min = y_center - radius
            b_axis_max = y_center + radius

            self.crop_ellipse(1, a_axis_min, a_axis_max, 2, b_axis_min, b_axis_max, flag_lost_value=flag_lost_value)
        elif isinstance(syned_boundary_object, TwoEllipses):
            a1_axis_min, a1_axis_max, b1_axis_min, b1_axis_max, \
                a2_axis_min, a2_axis_max, b2_axis_min, b2_axis_max = syned_boundary_object.get_boundaries()
            self.crop_ellipse_with_hole(1, a1_axis_min, a1_axis_max, a2_axis_min, a2_axis_max,
                                        2, b1_axis_min, b1_axis_max, b2_axis_min, b2_axis_max,
                                        flag_lost_value=flag_lost_value)
        else:
            raise Exception("Not good mirror boundary")

    def apply_boundaries_shadow(self, fhit_c=0, fshape=1, rlen1=0.0, rlen2=0.0, rwidx1=0.0, rwidx2=0.0,
                                flag_lost_value=-1):
        """
        Apply boundaries using the shadow3 flags and variables.

        Parameters
        ----------
        fhit_c: int, optional
            flag: mirror dimensions finite: yes (1), no(0).

        fshape: int, optional
            for fhit_c=1: mirror shape rectangular (1)
                full ellipse (2)
                ellipse with hole (3).

        rlen1: float, optional
            fshape=1: mirror half length +Y.
            fshape=3: internal minor axis (Y).

        rlen2: float, optional
            fshape=1: mirror half length -Y.
            fshape=2,3: external outline minor

        rwidx1: float, optional
            fshape=1: mirror half width +X.
            fshape=3: internal major axis (X).

        rwidx2: float, optional
            fshape=1: mirror half width -X.
            fshape=2,3: external outline major axis (X).

        flag_lost_value : float, optional
            the value to be assigned to the flagged bad rays.

        """
        if fhit_c == 0:
            return

        x =   self.get_column(1)
        y = self.get_column(2)
        flag = self.get_column(10)        # numpy.array(a3.getshonecol(10))

        if fshape == 1:  # rectangle
            x_min = -rwidx2
            x_max =  rwidx1
            y_min = -rlen2
            y_max =  rlen1
            self.crop_rectangle(1, x_min, x_max, 2, y_min, y_max, negative=False, flag_lost_value=flag_lost_value)
        elif fshape == 2: # ellipse
            self.crop_ellipse(1, -rwidx2/2, rwidx2/2, 2, -rlen2/2, rlen2/2, negative=False, flag_lost_value=flag_lost_value)
        elif fshape == 3:  # hole in ellipse
            raise Exception("Not yet implemented")

    def apply_attenuation(self, att1):
        """
        Apply an attenuation factor to the beam.

        Parameters
        ----------
        att1 : float or numpy array
            The attenuator factor in amplitude (real).
        """
        # att1 = numpy.sqrt(numpy.exp(-numpy.abs(DIST) * linear_attenuation_coefficient))
        self.rays[:, 7 - 1 ] *= att1
        self.rays[:, 8 - 1 ] *= att1
        self.rays[:, 9 - 1 ] *= att1
        self.rays[:, 16 - 1] *= att1
        self.rays[:, 17 - 1] *= att1
        self.rays[:, 18 - 1] *= att1

    def apply_reflectivity_s(self, Rs):
        """
        Apply sigma-reflectivity to the beam.

        Parameters
        ----------
        Rs : float
            The reflectivity value (real number, if complex, use apply_complex_reflectivity_s()).

        """
        if numpy.iscomplexobj(Rs):
            print(">>> Warning: using complex reflectivities. Use apply_complex_reflectivity_s() instead")
        self.rays[:, 6] *= Rs
        self.rays[:, 7] *= Rs
        self.rays[:, 8] *= Rs

    def apply_reflectivity_p(self, Rp):
        """
        Apply pi-reflectivity to the beam.

        Parameters
        ----------
        Rp : float
            The reflectivity value (real number, if complex, use apply_complex_reflectivity_p()).

        """
        if numpy.iscomplexobj(Rp):
            print(">>> Warning: using complex reflectivities. Use apply_complex_reflectivity_p() instead")

        self.rays[:, 15] *= Rp
        self.rays[:, 16] *= Rp
        self.rays[:, 17] *= Rp

    def apply_reflectivities(self, Rs, Rp):
        """
        Apply sigma- and pi- reflectivities to the beam.

        Parameters
        ----------
        Rs : float
            The reflectivity value (real number, if complex, use apply_complex_reflectivities()).

        Rp : float
            The reflectivity value (real number, if complex, use apply_complex_reflectivities()).

        """
        self.apply_reflectivity_s(Rs)
        self.apply_reflectivity_p(Rp)

    # complex reflectivities...
    def apply_complex_reflectivity_s(self, Rs):
        """
        Apply sigma-reflectivity to the beam.

        Parameters
        ----------
        Rs : complex
            The reflectivity value.

        """
        self.rays[:, 6] *= numpy.abs(Rs)
        self.rays[:, 7] *= numpy.abs(Rs)
        self.rays[:, 8] *= numpy.abs(Rs)
        self.rays[:, 13] += numpy.angle(Rs)

    def apply_complex_reflectivity_p(self, Rp):
        """
        Apply pi-reflectivity to the beam.

        Parameters
        ----------
        Rp : complex
            The reflectivity value.

        """
        self.rays[:, 15] *= numpy.abs(Rp)
        self.rays[:, 16] *= numpy.abs(Rp)
        self.rays[:, 17] *= numpy.abs(Rp)
        self.rays[:, 14] += numpy.angle(Rp)

    def apply_complex_reflectivities(self, Rs, Rp):
        """
        Apply sigma- and pi- reflectivities to the beam.

        Parameters
        ----------
        Rs : complex
            The reflectivity value.

        Rp : complex
            The reflectivity value.

        """
        self.apply_complex_reflectivity_s(Rs)
        self.apply_complex_reflectivity_p(Rp)

    # phases
    def add_phase_s(self, phase):
        """
        Add a sigma-phase to the beam.

        Parameters
        ----------
        phase : float
            phase angle in rad.

        """
        self.rays[:, 13] += phase

    def add_phase_p(self, phase):
        """
        Add a pi-phase to the beam.

        Parameters
        ----------
        phase : float
            phase angle in rad.

        """
        self.rays[:, 14] += phase

    def add_phases(self, phase_s, phase_p):
        """
        Add a sigma and pi phases to the beam.

        Parameters
        ----------
        phase_s : float
            The sigma phase in rad.

        phase_p : float
            the pi phase in rad.

        """
        self.add_phase_s(phase_s)
        self.add_phase_p(phase_p)

    #
    #  interfaces like in shadow3
    #
    def generate_source(self, source_object): #todo: remove?
        """
        Put rays that sample a given source_object. This option mimics the obsolete "source" in shadow3.
        It should not be used, only for compatibility purposes.

        Parameters
        ----------
        source_object : instance of a shadow4.source
            Instance of a source class that implements the get_rays() method.

        Returns
        -------
        S4Beam instance
            the new source. Note that the calling beam is also modified.

        """
        try:
            tmp = source_object.get_beam()
            self.rays = tmp.get_rays()
            return tmp
        except:
            raise Exception("shadow4 source class must implement get_rays method")

    def trace_oe(self, oe_object, n, overwrite=True): #todo: remove?
        """
        Modify rays to trace an optical element. This option mimics the obsolete "trace" in shadow3.
        It should not be used, only for compatibility purposes.

        Parameters
        ----------
        oe_object : instance of a shadow4 optical element.
            Instance of a source class that implements the trace_beam() method.

        n : int
            The element number (not used here)

        """
        try:
            beam_result = oe_object.trace_beam(self)
            if overwrite:
                self.rays = beam_result.rays
            return beam_result
        except:
            raise Exception("shadow4 class used a optical element must implement the trace_beam method")
    #
    # useful tools (labels)
    #

    @classmethod
    def column_names(cls):
        """
        returns a list with the names of shadow4 beam columns (the 18 columns in the beam plus the extended columns).

        Returns
        -------
        list
            The column names.

        """
        return [
            "X spatial coordinate",
            "Y spatial coordinate",
            "Z spatial coordinate",
            "X' direction or divergence",
            "Y' direction or divergence",
            "Z' direction or divergence",
            "X component of the electromagnetic vector (s-polariz)",
            "Y component of the electromagnetic vector (s-polariz)",
            "Z component of the electromagnetic vector (s-polariz)",
            "Lost ray flag",
            "Wavenumber",
            "Ray Index",
            "Optical path length",
            "\u03C6\u209B Phase (s-polarization)",
            "\u03C6\u209A Phase (p-polarization)",
            "X component of the electromagnetic vector (p-polariz)",
            "Y component of the electromagnetic vector (p-polariz)",
            "Z component of the electromagnetic vector (p-polariz)",
            "Wavelength",
            "R = \u221A(X\u00B2+Y\u00B2+Z\u00B2)",
            "Angle from Y axis",
            "Magnitude of the Electromagnetic vector",
            "|E\u209B|\u00B2 + |E\u209A|\u00B2 (total intensity)",
            "|E\u209B|\u00B2 (total intensity for s-polarization)",
            "|E\u209A|\u00B2 (total intensity for p-polarization)",
            "Photon Energy",
            "Kx = 2\u03C0 / \u03BB * X'",
            "Ky = 2\u03C0 / \u03BB * Y'",
            "Kz = 2\u03C0 / \u03BB * Z'",
            "S0-stokes = |E\u209B|\u00B2 + |E\u209A|\u00B2",
            "S1-stokes = |E\u209B|\u00B2 - |E\u209A|\u00B2",
            "S2-stokes = -2 |E\u209B| |E\u209A| cos(\u03C6\u209B-\u03C6\u209A)",
            "S3-stokes = 2 |E\u209B| |E\u209A| sin(\u03C6\u209B-\u03C6\u209A)",
            "Power = Intensity(col 23) * Energy (col 26)",
            "Angle-X with Y = |arcsin(X')|",
            "Angle-Z with Y = |arcsin(Z')|",
            "Angle-X with Y = |arcsin(X' - <X'>)|, <X'> intensity-weighted mean",
            "Angle-Z with Y = |arcsin(Z' - <Z'>)|, <Z'> intensity-weighted mean",
            "Phase difference \u03C6\u209B-\u03C6\u209A",
            "Complex electric field (s-polariz)",
            "Complex electric field (p-polariz)",
            "P1-normalized-stokes = S1/S0 ",
            "P2-normalized-stokes = S2/S0",
            "P3-normalized-stokes = S3/S0",
        ]

    @classmethod
    def column_units(cls):
        """
        returns a list with the column units of shadow4 beam columns (the 18 columns in the beam plus the extended columns).

        Returns
        -------
        list
            The column units.

        """
        return [
            "[m]",
            "[m]",
            "[m]",
            "[rad]",
            "[rad]",
            "[rad]",
            "",
            "",
            "",
            "",
            "[cm\u207B\u00B9]",
            "",
            "[m]",
            "[rad]",
            "[rad]",
            "",
            "",
            "",
            "[\u00C5]",
            "[m]",
            "[rad]",
            "",
            "",
            "",
            "",
            "[eV]",
            "[\u00C5\u207B\u00B9]",
            "[\u00C5\u207B\u00B9]",
            "[\u00C5\u207B\u00B9]",
            "",
            "",
            "",
            "",
            "",
            "[rad]",
            "[rad]",
            "[rad]",
            "[rad]",
            "[rad]",
            "",
            "",
            "",
            "",
            "",
        ]


    @classmethod
    def column_short_names(cls):
        """
        returns a list with the short-names of shadow4 beam columns (the 18 columns in the beam plus the extended columns).
        Useful for labeling plots.

        Returns
        -------
        list
            The column short-names.

        """
        return [
                "X","Y","Z",
                "X'", "Y'", "Z'",
                "Ex\u209B", "Ey\u209B", "Ez\u209B",
                "Flag","K","Idx","Opt. Path",
                "Phase\u209B","Phase\u209A",
                "Ex\u209A", "Ey\u209A", "Ez\u209A",
                "\u03BB",
                "R",
                "Angle from Y",
                "|E|",
                "I tot",
                "I s-pol",
                "I p-pol",
                "Energy",
                "Kx",
                "Ky",
                "Kz",
                "S0",
                "S1",
                "S2",
                "S3",
                "Power",
                "Angle X^Y",
                "Angle Z^Y",
                "Angle X^Y - mean",
                "Angle Z^Y - mean",
                "\u03C6\u209B-\u03C6\u209A", # phase_s - phase_p
                "complex E\u209B",
                "complex E\u209A",
                "P1=S1/S0",
                "P2=S2/S0",
                "P3=S3/S0",
        ]

    @classmethod
    def column_names_with_column_number(cls):
        """
        returns a list with the names of shadow4 beam columns including the column number (the 18 columns in the beam plus the extended columns).

        Returns
        -------
        list
            The column names.

        """
        names = cls.column_names()
        for i in range(len(names)): names[i] = "%2d: %s" % (i+1, names[i])
        return names

    @classmethod
    def column_short_names_with_column_number(cls):
        """
        returns a list with the short-names of shadow4 beam columns including the column number (the 18 columns in the beam plus the extended columns).

        Returns
        -------
        list
            The column names.

        """
        names = cls.column_short_names()
        for i in range(len(names)): names[i] = "%2d: %s" % (i+1, names[i])
        return names

    @classmethod
    def column_names_formatted(cls):
        return [
            r"$x$ [m]", #"x [user unit]"],
            r"$y$ [m]", #"y [user unit]"],
            r"$z$ [m]", #"z [user unit]"],
            r"$\dot{x}$ [rad]", #"x' [rads]"],
            r"$\dot{y}$ [rad]", #"y' [rads]"],
            r"$\dot{z}$ [rad]", #"z' [rads]"],
            r"$\mathbf{E}_{\sigma x}$", #"Es_x"],
            r"$\mathbf{E}_{\sigma y}$", #"Es_y"],
            r"$\mathbf{E}_{\sigma z}$", #"Es_z"],
            r"ray flag", #"Ray flag"],
            r"$K = \frac{2 \pi}{\lambda}$ [cm$^{-1}$]", #"K magnitude"], ## [r"E [eV]", "Energy"],
            r"Ray index", #"Ray index"],
            r"s", #"Opt. Path"],
            r"$\phi_{\sigma}$", #"phase_s"],
            r"$\phi_{\pi}$", #"phase_p"],
            r"$\mathbf{E}_{\pi x}$", #"Ep_x"],
            r"$\mathbf{E}_{\pi y}$", #"Ep_y"],
            r"$\mathbf{E}_{\pi z}$", #"Ep_z"],
            r"$\lambda$ [$\AA$]", #"wavelength"],
            r"$R= \sqrt{x^2+y^2+z^2}$", #"R [user unit]"],
            r"$\theta$", #"theta"],
            r"$\Vert\mathbf{E_{\sigma}}+\mathbf{E_{\pi}}\Vert$", #"Electromagnetic vector magnitude"],
            r"$\Vert\mathbf{E_{\sigma}}\Vert^2+\Vert\mathbf{E_{\pi}}\Vert^2$", #"intensity (weight column = 23: |E|^2 (total intensity))"],
            r"$\Vert\mathbf{E_{\sigma}}\Vert^2$", #"intensity (weight column = 24: |E_s|^2 (sigma intensity))"],
            r"$\Vert\mathbf{E_{\pi}}\Vert^2$", #"intensity (weight column = 25: |E_p|^2 (pi intensity))"],
            r"E [eV]", #"Energy"], #       [r"$K = \frac{2 \pi}{\lambda} [A^{-1}]$", "K magnitude"]
            r"$K_x = \frac{2 \pi}{\lambda} \dot{x}$ [$\AA^{-1}$]", #"K_x"],
            r"$K_y = \frac{2 \pi}{\lambda} \dot{y}$ [$\AA^{-1}$]", #"K_y"],
            r"$K_z = \frac{2 \pi}{\lambda} \dot{z}$ [$\AA^{-1}$]", #"K_z"],
            r"$S_0 = \Vert\mathbf{E}_{\sigma}\Vert^2 + \Vert\mathbf{E}_{\pi}\Vert^2 $", #"S0"],
            r"$S_1 = \Vert\mathbf{E}_{\sigma}\Vert^2 - \Vert\mathbf{E}_{\pi}\Vert^2 $", #"S1"],
            r"$S_2 = -2 \Vert\mathbf{E}_{\sigma}\Vert \cdot \Vert\mathbf{E}_{\pi}\Vert \cos{(\phi_{\sigma}-\phi_{\pi})}$", #"S2"],
            r"$S_3 = 2 \Vert\mathbf{E}_{\sigma}\Vert \cdot \Vert\mathbf{E}_{\pi}\Vert \sin{(\phi_{\sigma}-\phi_{\pi})}$", #"S3"],
            r"Power", #"Power", "Power",
            r"Angle X^Y [rad]", # "Angle X^Y [rad]"],
            r"Angle Z^Y [rad]", # "Angle Z^Y [rad]"],
            r"Angle X^Y - mean [rad]", # "Angle X^Y - mean [rad]"],
            r"Angle Z^Y - mean [rad]", # "Angle Z^Y - mean [rad]"],
            r"Phase difference $\phi_{s}-\phi_{p}$",
            r"complex $\mathbf{E}_{s}$",  # "Es_complex"],
            r"complex $\mathbf{E}_{p}$",  # "Es_complex"],
            r"$P_1 = S1/S0$",  # "P1"],
            r"$P_2 = S2/S0$",  # "P2"],
            r"$P_3 = S3/S0$",  # "P3"],
        ]

    @classmethod
    def column_names_formatted_with_column_number(cls):
        """
        returns a list with the formatted-names of shadow4 beam columns including the column number (the 18 columns in the beam plus the extended columns).

        Returns
        -------
        list
            The column names.

        """
        names = cls.column_names_formatted()
        for i in range(len(names)): names[i] = "%2d: %s" % (i+1, names[i])
        return names

    #
    # useful tools (h5 files)
    #
    def write_h5(self, filename, overwrite=True, simulation_name="run001", beam_name="begin"):
        """
        writes a beam in an h5 file.

        Parameters
        ----------
        filename : str
            file name.

        overwrite : boolean, optional
            if True, overwrite existing file (if False, the beam is appended in the existing file).

        simulation_name : str, optional
            a simulation name,

        beam_name : str, optional
            a beam name.

        """
        if overwrite:
            try:
                os.remove(filename)
            except:
                pass
            f = h5py.File(filename, 'w')
        else:
            f = h5py.File(filename, 'a')

        # header
        # point to the default data to be plotted
        f.attrs['default'] = 'entry'
        # give the HDF5 root some more attributes
        f.attrs['file_name'] = filename
        f.attrs['file_time'] = time.time()
        f.attrs['creator'] = "shadow4"
        f.attrs['HDF5_Version'] = h5py.version.hdf5_version
        f.attrs['h5py_version'] = h5py.version.version


        try:
            f1 = f[simulation_name]
        except:
            f1 = f.create_group(simulation_name)

        f1.attrs['NX_class'] = 'NXentry'
        f1.attrs['default'] = "begin"

        rays = self.get_rays()

        f2 = f1.create_group(beam_name)
        f2.attrs['NX_class'] = 'NXdata'
        f2.attrs['signal'] =  b'col03 z'
        f2.attrs['axes'] = b'col01 x'

        column_names = self.column_short_names_with_column_number()

        for i in range(18):
            column_name = column_names[i]
            # Y data
            ds = f2.create_dataset(column_name, data=rays[:,i].copy())
            ds.attrs['long_name'] = "column %s"%(i+1)  # suggested X axis plot label
        f.close()
        print("File written/updated: %s"%filename)

    @classmethod
    def load_h5(cls, filename, simulation_name="run001", beam_name="begin"):
        """
        Loads a beam from an h5 file.

        Parameters
        ----------
        filename : str
            file name.

        simulation_name : str, optional
            a simulation name,

        beam_name : str, optional
            a beam name.

        Returns
        -------
        S4beam instance
            The beam

        """
        f = h5py.File(filename, 'r')
        column_names = cls.column_short_names_with_column_number()

        try:
            x = (f["%s/%s/%s" % (simulation_name, beam_name, column_names[0])])[:]

            beam = S4Beam(N=x.size)
            rays = numpy.zeros( (x.size,18))
            for i in range(18):
                column_name = column_names[i]
                rays[:,i] = (f["%s/%s/%s"%(simulation_name,beam_name,column_name)])[:]
        except:
            f.close()
            raise Exception("Cannot find data in %s:/%s/%s" % (filename, simulation_name, beam_name))

        f.close()
        return S4Beam.initialize_from_array(rays)


    #
    # useful tools (compare beams)
    #
    def identical(self, beam2):
        """
        Compares two beams

        Parameters
        ----------
        beam2 : S4 instance
            the beam to compare with.

        Returns
        -------
        boolean
            True if the two beams are almost equal.

        """
        try:
            assert_almost_equal(self.rays,beam2.rays)
            return True
        except:
            return False

    def difference(self, beam2):
        """
        Compares two beams and prints the diferences in different columns.

        Parameters
        ----------
        beam2 : S4 instance
            the beam to compare with.


        """
        raysnew = beam2.rays
        fact  = 1.0
        for i in range(18):
            m0 = (raysnew[:, i] * fact).mean()
            m1 = self.rays[:, i].mean()
            if numpy.abs(m1) > 1e-10:
                print("\ncol %d, mean: beam_tocheck %g, beam %g , diff/beam %g: " % (i + 1, m0, m1, numpy.abs(m0 - m1) / numpy.abs(m1)))
            else:
                print("\ncol %d, mean: beam_tocheck %g, beam %g " % (i + 1, m0, m1))

            std0 = (raysnew[:, i] * fact).std()
            std1 = self.rays[:, i].std()
            if numpy.abs(std1) > 1e-10:
                print("col %d, std: beam_tocheck %g, beam %g , diff/beam %g" % (i + 1, std0, std1, numpy.abs(std0 - std1) / numpy.abs(std1)))
            else:
                print("col %d, std: beam_tocheck %g, beam %g " % (i + 1, std0, std1))

    def efields_orthogonal(self, accuracy=1e-10, verbose=0):
        """
        Checks orthogonality of electric vector sigma, electric vector pi and divection vector v

        Returns
        -------
        int
            1=They are orthogonal (correct), 0=not orthogonal (incorrect).

        """
        out = 1
        Es = self.get_columns([7, 8, 9]).T
        Ep = self.get_columns([16, 17, 18]).T
        v = self.get_columns([4, 5, 6]).T

        if numpy.any(numpy.abs(vector_modulus(v) -1)  > accuracy):
            out = 0
            print("|v| != 1 ")

        check_what = vector_dot(Es, Ep)
        if verbose: print("Es.Ep=", check_what)
        if numpy.any(numpy.abs(check_what) > accuracy):
            out = 0
            print("Es not perpendicular to Ep")

        check_what = vector_dot(Es, v)
        if verbose: print("Es.v=", check_what)
        if numpy.any(numpy.abs(check_what) > accuracy):
            out = 0
            print("Es not perpendicular to v")

        check_what = vector_dot(Ep, v)
        if verbose: print("Ep.v=", check_what)
        if numpy.any(numpy.abs(check_what) > accuracy):
            out = 0
            print("Ep not perpendicular to v" )

        return out

if __name__ == "__main__":
    if 0:
        print(S4Beam.column_names_with_column_number())
        print(S4Beam.column_short_names_with_column_number())
        print(S4Beam.column_names_formatted())
        print(S4Beam.column_names_formatted_with_column_number())
        print(S4Beam.get_UVW())

    if 0:
        B = S4Beam.initialize_as_pencil(N=1000)
        print(B.info())
        print("number of rays : ", B.N, B.get_number_of_rays())
        print("number of good rays : ", B.Ngood, B.get_number_of_rays(nolost=1))
        print("number of bad rays : ", B.Nbad, B.get_number_of_rays(nolost=2))

    if 0:
        B = S4Beam.initialize_as_pencil(N=2000)
        print(B.focnew_coeffs())
        print(B.efields_orthogonal())
        print(B.get_average(1), B.get_average(1, ref=23))
        print(B.isnan())

    if 0:  # check cleaned beam
        B = S4Beam.initialize_as_pencil(N=2000)
        print("Beam cleaned? ", B.is_cleaned())
        print("...reflagging 100, and cleaning...")
        B.rays[100:200, 9] = -1
        B.clean_lost_rays()
        print("Beam cleaned? ", B.is_cleaned())
        print("number of rays : ", B.N, B.get_number_of_rays())
        print("number of good rays : ", B.Ngood, B.get_number_of_rays(nolost=1))
        print("number of bad rays : ", B.Nbad, B.get_number_of_rays(nolost=2))
        print("number of stored rays: ", (B.Nstored))

        print("\n...reflagging 200, and NOT cleaning...")
        B.rays[1100:1300, 9] = -1
        print("Beam cleaned? ", B.is_cleaned())
        print("number of rays : ", B.N, B.get_number_of_rays())
        print("number of good rays : ", B.Ngood, B.get_number_of_rays(nolost=1))
        print("number of bad rays : ", B.Nbad, B.get_number_of_rays(nolost=2))
        print("number of stored rays: ", (B.Nstored))
        print("all : ", (B.get_rays(nolost=0)).shape, B.rays.shape, B.rays)
        print("good: ", (B.get_rays(nolost=1)).shape, B.rays_good.shape, B.rays_good)
        print("bad : ", (B.get_rays(nolost=2)).shape, B.rays_bad.shape, B.rays_bad)
        print("beam shape: ", B.rays.shape)
        print(B.get_column(12)[-1], B.rays.shape)


    if 0:  # check append beam
        A = S4Beam.initialize_as_pencil(N=1000)

        B = S4Beam.initialize_as_pencil(N=2000)
        print("Beam cleaned? ", B.is_cleaned())
        B.rays[100:200, 11] = -1
        B.clean_lost_rays()
        print("Beam cleaned? ", B.is_cleaned())
        print("last index: ", A.get_column(12)[-1])


        A.append_beam(B)
        print("last index: ", A.get_column(12)[-1])
        A.append_beam(B)
        print("last index: ", A.get_column(12)[-1])

        print("number of rays : ", A.N, A.get_number_of_rays())
        print("number of good rays : ", A.Ngood, A.get_number_of_rays(nolost=1))
        print("number of bad rays : ", A.Nbad, A.get_number_of_rays(nolost=2))
        print("number of stored rays: ", (A.Nstored))
        print("all : ", (A.get_rays(nolost=0)).shape, A.rays.shape, A.rays)
        print("good: ", (A.get_rays(nolost=1)).shape, A.rays_good.shape, A.rays_good)
        print("bad : ", (A.get_rays(nolost=2)).shape, A.rays_bad.shape, A.rays_bad)
        print("rays shape, Nstored: ", A.rays.shape, A.Nstored)
        print("last index: ", A.get_column(12)[-1])

    if 0:  # check names
        names1 = S4Beam.column_names_formatted()
        names2 = S4Beam.column_names_formatted_with_column_number()
        names3 = S4Beam.column_names()
        names4 = S4Beam.column_names_with_column_number()
        names5 = S4Beam.column_short_names()
        names6 = S4Beam.column_short_names_with_column_number()
        names7 = S4Beam.column_units()
        for i in range(len(names1)):
            print("\n", "===========================column ", i+1)
            print("\n", names1[i])
            print("\n", names1[i])
            print("\n", names2[i])
            print("\n", names3[i])
            print("\n", names4[i])
            print("\n", names5[i])
            print("\n", names6[i])
            print("\n", names7[i])






