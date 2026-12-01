from __future__ import division, absolute_import, print_function

import pytest
from numpy.testing import assert_almost_equal, assert_equal

import numpy as np

import gromacs.fileformats.xpm
from gromacs.formats import XPM

from ..datafiles import datafile


@pytest.fixture
def ssfile():
    return datafile("fileformats/ss.xpm.bz2")


@pytest.fixture
def xpm(ssfile):
    return XPM(filename=ssfile)


@pytest.fixture
def xpm_df(xpm):
    return xpm.to_df()


class TestXPM(object):
    def _run_tests(self, x):
        assert_equal(x.array.shape, (500, 769))
        assert_equal(x.xvalues, np.arange(0, 500))
        assert_equal(x.yvalues, np.arange(1, 770))
        assert_equal((x.array == "A-Helix").sum(), 292829)

    def test_constructor(self, xpm):
        self._run_tests(xpm)

    def test_read(self, ssfile):
        x = XPM()
        x.read(ssfile)
        self._run_tests(x)

    def test_reversed_by_default(self, xpm):
        assert xpm.reverse

    def test_to_pd(self, xpm_df):
        assert_equal(xpm_df.shape, (500, 770))

    def test_to_pd_types(self, xpm_df):
        time = xpm_df["Time"]
        assert len(time) == 500
        assert time.dtype == np.dtype("int64")  # true for this file

    def test_string_array_dtype(self, xpm):
        assert xpm.array.dtype.kind == "U"

    def test_numeric_array_dtype(self, tmp_path):
        xpmfile = tmp_path / "rmsd.xpm"
        xpmfile.write_text(
            "/* XPM */\n"
            "static char *gromacs_xpm[] = {\n"
            '"3 2   3 1",\n'
            '"A  c #FFFFFF " /* "0.0" */,\n'
            '"B  c #808080 " /* "0.5" */,\n'
            '"C  c #000000 " /* "1.0" */,\n'
            "/* x-axis:  0 1 2 */\n"
            "/* y-axis:  0 1 */\n"
            '"ABC",\n'
            '"CBA"\n'
        )
        x = XPM(filename=str(xpmfile))
        assert x.array.dtype == np.dtype("float64")
        assert_almost_equal(x.array, [[1.0, 0.0], [0.5, 0.5], [0.0, 1.0]])

    def test_boolean_array_dtype(self, tmp_path):
        xpmfile = tmp_path / "hbond.xpm"
        xpmfile.write_text(
            "/* XPM */\n"
            "static char *gromacs_xpm[] = {\n"
            '"2 2   2 1",\n'
            '"   c #FFFFFF " /* "None" */,\n'
            '"o  c #FF0000 " /* "Present" */,\n'
            "/* x-axis:  0 1 */\n"
            "/* y-axis:  0 1 */\n"
            '"o ",\n'
            '"oo"\n'
        )
        x = XPM(filename=str(xpmfile))
        assert x.array.dtype == np.dtype("bool")
        assert_equal(x.array, [[True, True], [True, False]])
