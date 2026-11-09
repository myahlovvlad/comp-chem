"""Python facade for the standalone Rust engine and explicit optional providers.

The native path requires Python's standard library only. This facade uses the
JSON CLI boundary; it is not a PyO3 extension and makes no ABI compatibility claim.
"""
from .api import calculate, compute_molecule, catalog
from .providers import properties,reaction,spectrum
from .native import run_request
__version__='0.2.0'
__all__=['calculate','compute_molecule','catalog','run_request']
