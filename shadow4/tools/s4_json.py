"""
JSON of shadow4 objects: the constructor arguments.

A shadow4 object is defined by the arguments of its constructor: the constructor computes internal data (e.g.
the surface of a curved mirror from its focal distances, the crystal or grating parameters, the mesh of a
numerical surface). The syned keys of the object do not contain all these arguments, so an object rebuilt from
the syned keys only (the syned default) is not the same object.

The mixin S4JsonArguments records the arguments of the outermost constructor call of every object of its
subclasses, writes them in the json key "s4_arguments" (next to the syned keys, that are unchanged, so that
the files are still read by syned and by syned.util.downgrade) and rebuilds the object calling the constructor
with them. Files without "s4_arguments" are read with the syned default (keys).

Put S4JsonArguments as FIRST base class, before the syned class, so that its to_dictionary() and
from_json_dictionary() are used.

Notes
-----
The arguments are the ones of the constructor: an object modified after its construction with setters is saved
as constructed (a warning is given at loading if the rebuilt syned keys differ from the saved ones).
"""
import functools
import inspect
import json
import warnings

import json_tricks

from syned.syned_object import SynedObject, JSON_RESERVED_KEYS, _encode_value

ARGUMENTS_KEY = "s4_arguments"
DABAX_KEY = "S4_DABAX"
DABAX_FIELDS = ("dabax_repository", "file_f0", "file_f1f2", "file_CrossSec", "file_Crystals")


def encode_argument(value):
    """Encodes a constructor argument for json: syned objects as dictionaries, dabax objects by their files."""
    if value.__class__.__name__ == "DabaxXraylib":
        return {DABAX_KEY: {field: getattr(value, "_" + field, None) for field in DABAX_FIELDS}}
    elif isinstance(value, (list, tuple)):
        return [encode_argument(v) for v in value]
    elif isinstance(value, dict):
        return {k: encode_argument(v) for k, v in value.items()}
    else:
        return _encode_value(value)


def decode_argument(value):
    """Inverse of encode_argument(), for values already decoded by syned (objects are objects)."""
    if isinstance(value, dict):
        if set(value.keys()) == {DABAX_KEY}:
            from dabax.dabax_xraylib import DabaxXraylib
            return DabaxXraylib(**{k: v for k, v in value[DABAX_KEY].items() if v is not None})
        return {k: decode_argument(v) for k, v in value.items()}
    elif isinstance(value, list):
        return [decode_argument(v) for v in value]
    else:
        return value


class S4JsonArguments(object):
    """
    Mixin: records the arguments of the outermost constructor call and uses them for the json file (see module).
    """

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        if "__init__" not in cls.__dict__: return
        init = cls.__dict__["__init__"]
        signature = inspect.signature(init)

        @functools.wraps(init)
        def __init__(self, *args, **kwargs):
            outermost = "_s4_arguments" not in self.__dict__
            if outermost: self.__dict__["_s4_arguments"] = None  # the constructors called by this one do not record
            init(self, *args, **kwargs)
            if outermost:
                bound = signature.bind(self, *args, **kwargs)
                bound.apply_defaults()
                arguments = {}
                for name, value in list(bound.arguments.items())[1:]:
                    kind = signature.parameters[name].kind
                    if kind == inspect.Parameter.VAR_KEYWORD: arguments.update(value)
                    elif kind != inspect.Parameter.VAR_POSITIONAL: arguments[name] = value
                self.__dict__["_s4_arguments"] = arguments

        cls.__init__ = __init__

    def get_constructor_arguments(self):
        """
        Returns the arguments of the constructor call that created this object.

        Returns
        -------
        dict or None
        """
        return self.__dict__.get("_s4_arguments", None)

    def to_dictionary(self):
        dictionary = super().to_dictionary()
        arguments = self.get_constructor_arguments()
        if arguments is not None:
            dictionary[ARGUMENTS_KEY] = {name: encode_argument(value) for name, value in arguments.items()}
        return dictionary

    @classmethod
    def from_json_dictionary(cls, dictionary, decode):
        if ARGUMENTS_KEY not in dictionary:  # file without the shadow4 arguments: syned default (keys)
            return super().from_json_dictionary(dictionary, decode)

        arguments = decode_argument(decode(dictionary[ARGUMENTS_KEY]))
        obj = cls(**arguments)

        saved = {k: v for k, v in dictionary.items() if k != ARGUMENTS_KEY}
        rebuilt = SynedObject.to_dictionary(obj)
        if _json_text(rebuilt) != _json_text(saved):
            warnings.warn("json: %s '%s' rebuilt from its constructor arguments has syned keys different from the "
                          "saved ones (object modified after its construction?)." %
                          (cls.__name__, arguments.get("name", "")), stacklevel=2)
        return obj


def _json_text(dictionary):
    keys = [k for k in dictionary if k not in JSON_RESERVED_KEYS]
    return json_tricks.dumps({k: dictionary[k] for k in keys}, sort_keys=True)
