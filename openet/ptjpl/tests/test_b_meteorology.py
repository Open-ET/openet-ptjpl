import ee
import pytest

import openet.ptjpl.meteorology as meteorology
import openet.ptjpl.utils as utils
# TODO: import utils from openet.core
# import openet.core.utils as utils


@pytest.mark.parametrize(
    'Ta_C, expected',
    [
        [-10, 1.0],
        [ 0, 1.0],
        [10, 1.23],
        [20, 2.33],
        [30, 4.23],
        [40, 7.35],
    ]
)
def test_SVP_kPa(Ta_C, expected, tol=0.01):
    output = utils.getinfo(meteorology.SVP_kPa(Ta_C=ee.Number(Ta_C)))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'Ea_kPa, SVP_kPa, expected',
    [
        [1.0, 1.0, 0.0],
        [1.2, 2.0, 0.8],
        [1.2, 4.0, 2.8],
        [1.2, 6.0, 4.8],
        [1.2, 8.0, 6.8],
    ]
)
def test_VPD_kPa(Ea_kPa, SVP_kPa, expected, tol=0.01):
    output = utils.constant_image_value(meteorology.VPD_kPa(
        Ea_kPa=ee.Image.constant(Ea_kPa), SVP_kPa=ee.Image.constant(SVP_kPa)
    ))
    assert abs(output['constant'] - expected) <= tol


def test_VPD_kPa_mask_negative():
    output = utils.constant_image_value(
        meteorology.VPD_kPa(Ea_kPa=ee.Image.constant(2), SVP_kPa=ee.Image.constant(1))
    )
    assert output['constant'] is None


@pytest.mark.parametrize(
    'Ea_kPa, SVP_kPa, expected',
    [
        [1.2, 1.0, 1.0],
        [1.2, 2.0, 0.6],
        [1.2, 4.0, 0.3],
        [1.2, 6.0, 0.2],
        [1.2, 8.0, 0.15],
    ]
)
def test_RH(Ea_kPa, SVP_kPa, expected, tol=0.01):
    output = utils.getinfo(meteorology.RH(Ea_kPa=ee.Number(Ea_kPa), SVP_kPa=SVP_kPa))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'Ta_C, RH, expected',
    [
        # RH 60%
        [10, 0.6,  2],
        [20, 0.6, 12],
        [30, 0.6, 22],
        [40, 0.6, 32],
        # RH 20%
        [10, 0.2, -6],
        [20, 0.2,  4],
        [30, 0.2, 14],
        [40, 0.2, 24],
    ]
)
def test_Td(Ta_C, RH, expected, tol=0.01):
    output = utils.constant_image_value(
        meteorology.Td(Ta_C=ee.Image.constant(Ta_C), RH=ee.Image.constant(RH))
    )
    assert abs(output['constant'] - expected) <= tol


@pytest.mark.parametrize(
    'RH, expected',
    [
        [0.0, 0.0],
        [0.1, 0.0001],
        [0.2, 0.0016],
        [0.4, 0.0256],
        [0.6, 0.1296],
        [0.8, 0.4096],
        [1.0, 1.0],
    ]
)
def test_fwet(RH, expected, tol=0.0001):
    output = utils.getinfo(meteorology.fwet(RH=ee.Number(RH)))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'Ta_C, expected',
    [
        [-10, 0.02],
        [  0, 0.04],
        [ 10, 0.08],
        [ 20, 0.14],
        [ 30, 0.24],
        [ 40, 0.39],
    ]
)
def test_delta(Ta_C, expected, tol=0.01):
    output = utils.constant_image_value(meteorology.delta(Ta_C=ee.Image.constant(Ta_C)))
    assert abs(output['constant'] - expected) <= tol


@pytest.mark.parametrize(
    'delta, expected',
    [
        [0.0, 0.0],
        [0.1, 0.60],
        [0.2, 0.75],
        [0.3, 0.82],
        [0.4, 0.86],
    ]
)
def test_epsilon(delta, expected, tol=0.01):
    output = utils.getinfo(meteorology.epsilon(delta=ee.Number(delta)))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'RH, VPD_kPa, expected',
    [
        [1.00, 0.0, 1.0],
        [0.60, 0.8, 0.6645],
        [0.30, 2.8, 0.0344],
        [0.20, 4.8, 0.0004],
        [0.15, 6.8, 0.0000],
    ]
)
def test_fSM(RH, VPD_kPa, expected, tol=0.0001):
    output = utils.getinfo(meteorology.fSM(RH=ee.Number(RH), VPD_kPa=ee.Number(VPD_kPa)))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'Ta_C, Topt, expected',
    [
        [-10, 35, 0.19],
        [  0, 35, 0.37],
        [ 10, 35, 0.60],
        [ 20, 35, 0.83],
        [ 30, 35, 0.98],
        [ 40, 35, 0.98],
    ]
)
def test_fT(Ta_C, Topt, expected, tol=0.01):
    output = utils.getinfo(meteorology.fT(Ta_C=ee.Number(Ta_C), Topt=Topt))
    assert abs(output - expected) <= tol
