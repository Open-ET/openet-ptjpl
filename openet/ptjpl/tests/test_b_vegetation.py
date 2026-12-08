import ee
import pytest

import openet.ptjpl.vegetation as vegetation
import openet.ptjpl.utils as utils
# TODO: import utils from openet.core
# import openet.core.utils as utils


@pytest.mark.parametrize(
    'NDVI, expected',
    [
        [-1.0, -0.32],
        [-0.1,  0.09],
        [ 0.0,  0.13],
        [ 0.1,  0.18],
        [ 0.2,  0.22],
        [ 0.4,  0.31],
        [ 0.8,  0.49],
        [ 1.0,  0.58],
    ]
)
def test_SAVI(NDVI, expected, tol=0.01):
    output = utils.getinfo(vegetation.SAVI(NDVI=ee.Number(NDVI)))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'SAVI, expected',
    [
        [-0.1, 0.0],
        [ 0.0, 0.0],
        [ 0.1, 0.09],
        [ 0.2, 0.22],
        [ 0.3, 0.36],
        [ 0.4, 0.50],
        [ 0.5, 0.63],
        [ 0.6, 0.77],
    ]
)
def test_fAPAR(SAVI, expected, tol=0.01):
    output = utils.getinfo(vegetation.fAPAR(SAVI=ee.Number(SAVI)))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'NDVI, expected',
    [
        [-1.0, 0.0],
        [-0.1, 0.0],
        [ 0.0, 0.0],
        [ 0.1, 0.05],
        [ 0.2, 0.15],
        [ 0.4, 0.35],
        [ 0.8, 0.75],
        [ 1.0, 0.95],
    ]
)
def test_fIPAR(NDVI, expected, tol=0.01):
    output = utils.getinfo(vegetation.fIPAR(NDVI=ee.Number(NDVI)))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'NDVI, expected',
    [
        [-1.0, 0.0],
        [-0.1, 0.0],
        [0.0, 0.0],
        [0.1, 0.10],
        [0.2, 0.33],
        [0.4, 0.86],
        [0.8, 2.77],
        [1.0, 5.99],
    ]
)
def test_LAI(NDVI, expected, tol=0.01):
    output = utils.getinfo(vegetation.LAI(NDVI=ee.Number(NDVI)))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'fAPAR, fIPAR, expected',
    [
        [0.0, 0.0, 0.0],
        [0.0, 0.2, 0.0],
        #
        [0.2, 0.1, 1.0],
        [0.2, 0.2, 1.0],
        [0.2, 0.3, 0.67],
        #
        [0.6, 0.4, 1.0],
        [0.6, 0.6, 1.0],
        [0.6, 0.8, 0.75],
    ]
)
def test_fg(fAPAR, fIPAR, expected, tol=0.01):
    output = utils.getinfo(vegetation.fg(fAPAR=ee.Number(fAPAR), fIPAR=fIPAR))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'fAPAR, fAPARmax, expected',
    [
        [0.0, 0.4, 0.0],
        [0.2, 0.4, 0.5],
        [0.4, 0.4, 1.0],
        [0.6, 0.4, 1.0],
        [0.8, 0.4, 1.0],
    ]
)
def test_fM(fAPAR, fAPARmax, expected, tol=0.0001):
    output = utils.getinfo(vegetation.fM(fAPAR=ee.Number(fAPAR), fAPARmax=ee.Number(fAPARmax)))
    assert abs(output - expected) <= tol
