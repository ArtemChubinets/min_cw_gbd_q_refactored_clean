"""Compatibility imports for the Sage/Python Brouwer–Zimmermann solver."""

from .src.python.zimmermann import ZimmermannTimeout, zimmermann_word

__all__ = ['ZimmermannTimeout', 'zimmermann_word']
