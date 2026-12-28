from setuptools import find_packages, setup

setup(
    name='phlame',
    version='1.2.0',
    packages=find_packages(),
    description='Novelty-aware intraspecies profiling of metagenome samples',
    url='https://github.com/quevan/phlame',
    author='Evan Qu',
    author_email='equ@mit.edu',
    license='MIT',
    scripts=['bin/phlame'],
    python_requires='>=3.8',
    install_requires=[
    'numpy',
    'pandas',
    'matplotlib',
    'biopython',
    'ete3',
    'statsmodels',
    'pytest',
    'six',
    'legacy-cgi; python_version >= "3.13"',
    ],

)
