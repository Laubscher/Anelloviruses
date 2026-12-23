from setuptools import Extension, setup

setup(ext_modules=[Extension("scanellome_db._nt_fast", ["scanellome_db/_nt_fast.cpp"],
                             language="c++", optional=True)])
