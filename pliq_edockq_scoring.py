"""Backward-compatible alias: the PLIQ scoring code lives in ``pliq.scoring`` since ver8
(it is now installed with the package). Every name, including private helpers, is re-exported."""
import pliq.scoring as _scoring

globals().update({k: v for k, v in vars(_scoring).items() if not k.startswith("__")})
__all__ = list(_scoring.__all__)
