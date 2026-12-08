from datetime import datetime, UTC

import ee
import pytest

import openet.ptjpl.ptjpl as model
import openet.ptjpl.utils as utils
# TODO: import utils from openet.core
# import openet.core.utils as utils


# TODO: Try moving to conftest and/or make a fixture
SCENE_ID = 'LC08_044033_20170716'
SCENE_TIME = 1500230731090
SCENE_DT = datetime.fromtimestamp(SCENE_TIME / 1000.0, tz=UTC)
# SCENE_DT = datetime.strptime(SCENE_ID[-8:], '%Y%m%d')
SCENE_DATE = SCENE_DT.strftime('%Y-%m-%d')
# SCENE_TIME = utils.millis(SCENE_DT)


@pytest.mark.parametrize(
    'SWin, albedo, expected',
    [
        [900, 0.1,  90],
        [900, 0.2, 180],
        [900, 0.0,   0],
    ]
)
def test_SWout(SWin, albedo, expected, tol=0.0001):
    output = utils.getinfo(model.SWout(SWin=ee.Number(SWin), albedo=ee.Number(albedo)))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'Ta_K, Ea_Pa, expected',
    [
        [ 0 + 273.13, 1200, 251],
        [10 + 273.13, 1200, 290],
        [20 + 273.13, 1200, 331],
        [30 + 273.13, 1200, 377],
        [40 + 273.13, 1200, 427],
    ]
)
def test_LWin(Ta_K, Ea_Pa, expected, tol=1):
    output = utils.constant_image_value(
        model.LWin(Ta_K=ee.Image.constant(Ta_K), Ea_Pa=ee.Image.constant(Ea_Pa))
    )
    assert abs(output['constant'] - expected) <= tol


@pytest.mark.parametrize(
    'LST, emissivity, expected',
    [
        [285, 0.9800, 367],
        [295, 0.9800, 420],
        [305, 0.9800, 481],
        [315, 0.9800, 547],
        [325, 0.9800, 620],
    ]
)
def test_LWout(LST, emissivity, expected, tol=1):
    output = utils.constant_image_value(
        model.LWout(LST=ee.Image.constant(LST), emissivity=emissivity)
    )
    assert abs(output['constant'] - expected) <= tol


@pytest.mark.parametrize(
    'SWin, SWout, expected',
    [
        [925, 100, 825],
        [900, 175, 725],
        [900,   0, 900],
    ]
)
def test_SWnet(SWin, SWout, expected, tol=1):
    output = utils.getinfo(model.SWnet(SWin=ee.Number(SWin), SWout=SWout))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'LWin, LWout, expected',
    [
        [425, 475,  -50],
        [425, 625, -200],
        [425, 475,  -50],
    ]
)
def test_LWnet(LWin, LWout, expected, tol=1):
    output = utils.getinfo(model.LWnet(LWin=ee.Number(LWin), LWout=LWout))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'SWin, SWout, LWin, LWout, expected',
    [
        [925, 100, 425, 475, 775],
        [900, 175, 425, 625, 525],
        [900,   0, 425, 475, 850],
    ]
)
def test_Rn(SWin, SWout, LWin, LWout, expected, tol=1):
    output = utils.getinfo(
        model.Rn(SWin=ee.Number(SWin), SWout=SWout, LWin=ee.Number(LWin), LWout=LWout)
    )
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'Rn, hour_of_day, sunrise_hour, daylight_hours, expected',
    [
        [775, 10.5, 4.75, 14.5, 417],
        [525, 10.5, 4.75, 14.5, 282],
        [850, 10.5, 4.75, 14.5, 457],
    ]
)
def test_Rnd(Rn, hour_of_day, sunrise_hour, daylight_hours, expected, tol=1):
    output = utils.getinfo(
        model.Rnd(
            Rn=ee.Number(Rn),
            hour_of_day=ee.Number(hour_of_day),
            sunrise_hour=ee.Number(sunrise_hour),
            daylight_hours=ee.Number(daylight_hours),
        )
    )
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'Rn, LAI, water_mask, expected',
    [
        [775, 3.0, 0, 128],
        [525, 0.2, 0, 466],
        [850, 0.0, 1, None],
        #
        [775, 3.2, 0, 113],
    ]
)
def test_Rns(Rn, LAI, water_mask, expected, tol=1):
    output = utils.constant_image_value(
        model.Rns(
            Rn=ee.Image.constant(Rn), LAI=ee.Image.constant(LAI),
            water_mask=ee.Image.constant(water_mask))
    )
    if expected is None:
        assert output['constant'] is None
    else:
        assert abs(output['constant'] - expected) <= tol


@pytest.mark.parametrize(
    'Rn, Rns, water_mask, expected',
    [
        [775, 125, 0, 650],
        [525, 475, 0,  50],
        [850, 0, 1, None],
    ]
)
def test_Rnc(Rn, Rns, water_mask, expected, tol=1):
    output = utils.constant_image_value(
        model.Rnc(
            Rn=ee.Image.constant(Rn),
            # This assumes values of 0 are water pixels that should be masked
            Rns=ee.Image.constant(Rns).selfMask(),
            water_mask=ee.Image.constant(water_mask),
        )
    )
    if expected is None:
        assert output['constant'] is None
    else:
        assert abs(output['constant'] - expected) <= tol


@pytest.mark.parametrize(
    'WST, Td_C, U, SWnet, Rn, water_mask, expected',
    [
        [30, 22, 3.0, 900, 850, 1, 750],
        # Check sensitivity to dew point temperature
        [30, 10, 3.0, 900, 850, 1, 505],
        [30, 15, 3.0, 900, 850, 1, 611],
        [30, 20, 3.0, 900, 850, 1, 711],
        [30, 25, 3.0, 900, 850, 1, 807],
        # Check sensitivity to wind
        [30, 20, 1.0, 900, 850, 1, 797],
        [30, 20, 5.0, 900, 850, 1, 626],
    ]
)
def test_W(WST, Td_C, U, SWnet, Rn, water_mask, expected, tol=1):
    output = utils.constant_image_value(
        model.W(
            WST=ee.Image.constant(WST),
            Td_C=ee.Image.constant(Td_C),
            U=ee.Image.constant(U),
            SWnet=ee.Image.constant(SWnet),
            Rn=ee.Image.constant(Rn),
            water_mask=ee.Image.constant(water_mask),
        )
    )
    if expected is None:
        assert output['constant'] is None
    else:
        assert abs(output['constant'] - expected) <= tol


@pytest.mark.parametrize(
    'Rn, Rns, fipar, W, water_mask, expected',
    [
        [775, 125, 0.8, 0.0, 0, 44],
        [525, 475, 0.1, 0.0, 0, 151],
        [850,   0, 0.1, 750, 1, 750],
        # Check g_max_proportion clamping
        [500, 100, 0.0, 0, 0, 35],
    ]
)
def test_G(Rn, Rns, fipar, W, water_mask, expected, tol=1):
    output = utils.constant_image_value(
        model.G(
            Rn=ee.Image.constant(Rn),
            # This assumes values of 0 are water pixels that should be masked
            Rns=ee.Image.constant(Rns).selfMask(),
            fIPAR=ee.Number(fipar),
            W=ee.Image.constant(W),
            water_mask=ee.Image.constant(water_mask),
        )
    )
    assert abs(output['constant'] - expected) <= tol


@pytest.mark.parametrize(
    'Rnc, fwet, fg, fT, fM, epsilon, expected',
    [
        [650, 0.0009, 0.8, 1.0, 1.0, 0.85, 556],
        [ 50, 0.0010, 1.0, 1.0, 0.5, 0.85,  26],
    ]
)
def test_LEc(fwet, fg, fT, fM, epsilon, Rnc, expected, tol=1):
    output = utils.getinfo(
        model.LEc(Rnc=ee.Number(Rnc), fwet=ee.Number(fwet), fg=fg, fT=fT, fM=fM, epsilon=epsilon)
    )
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'Rns, G, fwet, fSM, epsilon, expected',
    [
        [125,  50, 0.0009, 0.00005, 0.85, 0.08],
        [475, 150, 0.0010, 0.00005, 0.85, 0.37],
    ]
)
def test_LEs(Rns, G, fwet, fSM, epsilon, expected, tol=0.01):
    output = utils.getinfo(
        model.LEs(Rns=ee.Number(Rns), G=G, fwet=ee.Number(fwet), fSM=fSM, epsilon=epsilon)
    )
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'Rnc, fwet, epsilon, expected',
    [
        [650, 0.0009, 0.85, 0.62],
        [ 50, 0.0010, 0.85, 0.05],
    ]
)
def test_LEi(Rnc, fwet, epsilon, expected, tol=0.01):
    output = utils.getinfo(model.LEi(Rnc=ee.Number(Rnc), fwet=ee.Number(fwet), epsilon=epsilon))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'Rn, G, epsilon, expected',
    [
        [775,  50, 0.85, 776],
        [525, 150, 0.85, 401],
        [850, 750, 0.85, 107],
    ]
)
def test_PET(Rn, G, epsilon, expected, tol=1):
    output = utils.constant_image_value(model.PET(Rn=ee.Image.constant(Rn), G=G, epsilon=epsilon))
    assert abs(output['constant'] - expected) <= tol


@pytest.mark.parametrize(
    'LEc, LEs, LEi, PET, water_mask, expected',
    [
        [575, 0.1, 0.5, 775, 0, 575.6],
        [ 25, 0.5, 0.1, 400, 0,  25.6],
        [  0, 0, 0, 100, 1, 100],
    ]
)
def test_LE(LEc, LEs, LEi, PET, water_mask, expected, tol=0.1):
    output = utils.constant_image_value(
        model.LE(
            LEc=ee.Image.constant(LEc), LEs=LEs, LEi=LEi,
            PET=ee.Image.constant(PET),
            water_mask=ee.Image.constant(water_mask),
        )
    )
    assert abs(output['constant'] - expected) <= tol


@pytest.mark.parametrize(
    'LE, Rn, G, expected',
    [
        [575, 775,   50, 0.79],
        [ 25, 525,  150, 0.06],
        [100, 850,  750, 1.0],
    ]
)
def test_EF(LE, Rn, G, expected, tol=0.01):
    output = utils.getinfo(model.EF(LE=ee.Number(LE), Rn=ee.Number(Rn), G=G))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'EF, Rnd, expected',
    [
        [0.8, 425, 340],
        [0.1, 300,  30],
        [1.0, 450, 450],
    ]
)
def test_LEd(EF, Rnd, expected, tol=1):
    output = utils.getinfo(model.LEd(EF=ee.Number(EF), Rnd=Rnd))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'LEd, daylight_hours, expected',
    [
        [340, 14, 7.0],
        [ 30, 14, 0.6],
        [450, 14, 9.3],
        # Test max(0)
        [-10, 14, 0.0],
    ]
)
def test_ET(LEd, daylight_hours, expected, tol=0.1):
    output = utils.getinfo(model.ET(
        LEd=ee.Number(LEd), daylight_hours=ee.Number(daylight_hours)
    ))
    assert abs(output - expected) <= tol


@pytest.mark.parametrize(
    'LE, PET, expected',
    [
        [550, 800, 0.6875],
        [ 50, 400, 0.125],
        [100, 100, 1.0],
    ]
)
def test_ESI(LE, PET, expected, tol=0.1):
    output = utils.getinfo(model.ESI(LE=ee.Number(LE), PET=PET))
    assert abs(output - expected) <= tol
