"""
This module calculates near-surface meteorology for PT-JPL.
Gregory Halverson, Jet Propulsion Laboratory
"""

__author__ = "Gregory Halverson"

# Psychrometric constant gamma in pascals over kelvin
# Same as value for ventilated (Asmann type) psychrometers, with an air movement of 5 m/s
# http://www.fao.org/docrep/x0490e/x0490e07.htm
PSYCHROMETRIC_GAMMA = 0.0662  # Pa/K


def SVP_kPa(Ta_C):
    """Saturation vapor pressure [kPa]

    Parameters
    ----------
    Ta_C : ee.Image, ee.Number
        Near-surface air temperature [C]

    Returns
    -------
    ee.Image
    """
    return Ta_C.multiply(17.27).divide(Ta_C.add(237.7)).exp().multiply(0.611).max(1)


def VPD_kPa(Ea_kPa, SVP_kPa):
    """Vapor pressure deficit [kPa]

    Parameters
    ----------
    Ea_kPa : ee.Image
        Water vapor pressure [kPa]
    SVP_kPa : ee.Image
        Saturation vapor pressure [kPa]

    Returns
    -------
    ee.Image
    """
    VPD = SVP_kPa.subtract(Ea_kPa)

    # Lower bound of vapor pressure deficit is zero, negative values replaced with nodata
    VPD = VPD.updateMask(VPD.gte(0))

    return VPD


def RH(Ea_kPa, SVP_kPa):
    """Relative humidity [0-1]

    Parameters
    ----------
    Ea_kPa : ee.Image, ee.Number
        Water vapor pressure [kPa]
    SVP_kPa : ee.Image, ee.Number
        Saturation vapor pressure [kPa]

    Returns
    -------
    ee.Image
    """
    return Ea_kPa.divide(SVP_kPa).min(1)


def Td(Ta_C, RH):
    """Dew point temperature [C]

    Parameters
    ----------
    Ta_C : ee.Image, ee.Number
        Near-surface air temperature [C]
    RH : ee.Image, ee.Number
        Relative humidity [0-1

    Returns
    -------
    ee.Image
    """
    return RH.multiply(-100).add(100).divide(-5).add(Ta_C)
    # return RH.expression("Ta_C - ((100 - RH * 100) / 5.0)", {"Ta_C": Ta_C, "RH": RH})


def delta(Ta_C):
    """Slope of saturation vapor pressure to air temperature

    Parameters
    ----------
    Ta_C : ee.Image
        Near-surface air temperature [C]

    Returns
    -------
    ee.Image
    """
    return Ta_C.expression(
        '4098 * (0.6108 * exp(17.27 * Ta_C / (237.7 + Ta_C))) / (Ta_C + 237.3) ** 2',
        {'Ta_C': Ta_C}
    )
    #return (
    #     Ta_C.multiply(17.27).divide(Ta_C.add(237.7)).exp()
    #    .multiply(0.6108 * 4098).divide(Ta_C.add(237.3).pow(2))
    #)


def epsilon(delta):
    """Energy partitioning coefficient"""
    return delta.divide(delta.add(PSYCHROMETRIC_GAMMA))


def fwet(RH):
    """Relative surface wetness [0-1]

    Parameters
    ----------
    RH : ee.Image, ee.Number
        Relative humidity [0-1]

    Returns
    -------
    ee.Image
    """
    return RH.pow(4)


def fSM(RH, VPD_kPa, beta=1.0):
    """Soil moisture constraint

    Parameters
    ----------
    RH : ee.Image, ee.Number
        Relative humidity [0-1]
    VPD_kPa : ee.Image, ee.Number
        Vapor pressure deficit [kPa]
    beta : float, optional

    Returns
    -------
    ee.Image
    """
    return RH.pow(VPD_kPa.divide(beta)).clamp(0, 1)


def fT(Ta_C, Topt):
    """Plant temperature constraint

    Parameters
    ----------
    Ta_C : ee.Image, ee.Number
        Near-surface air temperature [C]
    Topt : ee.Image, ee.Number
        Optimum temperature [C]

    Returns
    -------
    ee.Image
    """
    return Ta_C.subtract(Topt).divide(Topt).pow(2).multiply(-1).exp()
    # return Ta_C.expression(
    #     'exp(-(((Ta_C - Topt) / Topt) ** 2))', {'Ta_C': Ta_C, 'Topt': Topt}
    # )
