import os

from setuptools import Extension, setup

setup(
    ext_modules=[
        Extension(
            "pyncoils._ncoils",
            sources=["src/pyncoils/_ncoils.pyx", "src/pyncoils/coils.c"],
            depends=["src/pyncoils/coils.h"],
            include_dirs=["src/pyncoils"],
            libraries=["m"],
        )
    ]
)
