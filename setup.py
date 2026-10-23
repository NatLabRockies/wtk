"""
setup.py
"""
import os
import logging
from codecs import open
from setuptools import setup, find_packages
from setuptools.command.develop import develop
from subprocess import check_call
import shlex

logger = logging.getLogger(__name__)


here = os.path.abspath(os.path.dirname(__file__))

with open(os.path.join(here, "README.rst"), encoding="utf-8") as f:
    readme = f.read()

with open(os.path.join(here, "wtk", "version.py"), encoding="utf-8") as f:
    version = f.read()

version = version.split('=')[-1].strip().strip('"').strip("'")


class PostDevelopCommand(develop):
    """
    Class to run post setup commands
    """

    def run(self):
        """
        Run method that tries to install pre-commit hooks
        """
        try:
            check_call(shlex.split("pre-commit install"))
        except Exception as e:
            logger.warning("Unable to run 'pre-commit install': {}"
                           .format(e))
        develop.run(self)


with open("requirements.txt") as f:
    install_requires = f.readlines()

test_requires = ["pytest>=5.2", ]


setup(
    name="NLR-wtk",
    version=version,
    description="Wind and weather resource data post-processing (WRF/HRRR/ERA5 to reV-compliant HDF5)",
    long_description=readme,
    author="Michael Rossol, Grant Buster, Paul Pinchuk, Ethan Young, Nicola Bodini",
    author_email="nicola.bodini@nlr.gov",
    url="https://github.com/NatLabRockies/wtk",
    packages=find_packages(),
    package_dir={"wtk": "wtk"},
    entry_points={
        "console_scripts": ["wtk=wtk.cli:main",
                            ],
    },
    include_package_data=True,
    license="BSD license",
    zip_safe=False,
    keywords="wtk",
    python_requires='>=3.9',
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "License :: OSI Approved :: BSD License",
        "Natural Language :: English",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
    ],
    test_suite="tests",
    install_requires=install_requires,
    extras_require={
        "test": test_requires,
        "dev": test_requires + ["flake8", "pre-commit", "pylint"]
    },
    cmdclass={"develop": PostDevelopCommand},
)
