"""
OpenET implementation of PT-JPL from LST
Gregory Halverson, Jet Propulsion Laboratory
"""
import math

import ee

# from openet.ptjpl.daily_integration import daily_integration
# from openet.ptjpl.meteorology import meteorology

__author__ = "Gregory Halverson"

# SI units watts per square meter per kelvin to the fourth
STEFAN_BOLTZMAN_CONSTANT = 5.67036713e-8

# Priestley-Taylor coefficient alpha
PT_ALPHA = 1.26

# Psychrometric constant gamma in pascals over kelvin
# Same as value for ventilated (Asmann type) psychrometers, with an air movement of 5 m/s
# http://www.fao.org/docrep/x0490e/x0490e07.htm
PSYCHROMETRIC_GAMMA = 0.0662  # Pa/K


def SAVI(NDVI):
    """Soil adjusted vegetation index

    Parameters
    ----------
    NDVI : ee.Image, ee.Number
        Normalized difference vegetation index

    Returns
    -------
    ee.Image
    """
    return NDVI.multiply(0.45).add(0.132)


def fAPAR(SAVI):
    """Fraction of absorbed photosynthetically active radiation

    Parameters
    ----------
    SAVI : ee.Image, ee.Number
        Soil adjusted vegetation index

    Returns
    -------
    ee.Image
    """
    return SAVI.multiply(1.3632).subtract(0.048).clamp(0, 1)


def fIPAR(NDVI):
    """Fraction of intercepted photosynthetically active radiation

    Parameters
    ----------
    NDVI : ee.Image, ee.Number
        Normalized difference vegetation index

    Returns
    -------
    ee.Image
    """
    return NDVI.subtract(0.05).clamp(0, 1)


def LAI(NDVI, KPAR=0.5):
    """Leaf area index

    Parameters
    ----------
    NDVI : ee.Image, ee.Number
        Normalized difference vegetation index
    KPAR : float, optional

    Returns
    -------
    ee.Image
    """
    return fIPAR(NDVI).multiply(-1).add(1).log().multiply(-1).multiply(1 / KPAR)
    # return fIPAR.expression('-log(1 - fIPAR) * (1 / KPAR)', {'fIPAR': fIPAR, 'KPAR': KPAR})


def SWout(SWin, albedo):
    """Outgoing shortwave radiation [W m-2]

    Parameters
    ----------
    SWin : ee.Image, ee.Number
        Incoming shortwave radiation [W m-2]
    albedo : ee.Image, ee.Number
        Land-surface albedo

    Returns
    -------
    ee.Image
    """
    return SWin.multiply(albedo)


def LWin(Ta_K, Ea_Pa):
    """Incoming longwave radiation [W m-2]

    Parameters
    ----------
    Ta_K : ee.Image
        Near-surface air temperature [K]
    Ea_Pa : ee.Image
        Near-surface vapor pressure [Pa]

    Returns
    -------
    ee.Image

    References
    ----------
    Verma et. al. (2016). Global Surface Net-Radiation at 5 km from MODIS Terra.
    Remote Sens. 2016, 8(9), 739; https://doi.org/10.3390/rs8090739
    """
    # Calculate atmospheric emissivity
    eta1 = Ea_Pa.divide(Ta_K).multiply(0.465)
    atmospheric_emissivity = eta1.expression(
        '1 - (1 + eta1) * exp(-sqrt(1.2 + 3 * eta1))', {'eta1': eta1}
    )

    return Ta_K.expression(
        'atmospheric_emissivity * STEFAN_BOLTZMAN_CONSTANT * Ta_K ** 4',
        {
            'Ta_K': Ta_K,
            'atmospheric_emissivity': atmospheric_emissivity,
            'STEFAN_BOLTZMAN_CONSTANT': STEFAN_BOLTZMAN_CONSTANT,
        }
    )


def LWout(LST, emissivity):
    """Outgoing longwave radiation [W m-2]

    Parameters
    ----------
    LST : ee.Image, ee.Number
        Land-surface temperature [K]
    emissivity : ee.Image, ee.Number
        Land-surface emissivity

    Returns
    -------
    ee.Image
    """
    return LST.pow(4).multiply(emissivity).multiply(STEFAN_BOLTZMAN_CONSTANT)
    # return LST.expression(
    #     'emissivity * STEFAN_BOLTZMAN_CONSTANT * (LST ** 4)',
    #     {
    #         'LST': LST,
    #         'emissivity': emissivity,
    #         'STEFAN_BOLTZMAN_CONSTANT': STEFAN_BOLTZMAN_CONSTANT,
    #     }
    # )


def SWnet(SWin, SWout):
    """Net shortwave radiation [W m-2]

    Parameters
    ----------
    SWin : ee.Image, ee.Number
        Incoming shortwave radiation [W m-2]
    SWout : ee.Image, ee.Number
        Outgoing shortwave radiation [W m-2]

    Returns
    -------
    ee.Image
    """
    return SWin.subtract(SWout)


def LWnet(LWin, LWout):
    """Net longwave radiation [W m-2]

    Parameters
    ----------
    LWin : ee.Image, ee.Number
        Incoming longwave radiation [W m-2]
    LWout : ee.Image, ee.Number
        Outgoing longwave radiation [W m-2]

    Returns
    -------
    ee.Image
    """
    return LWin.subtract(LWout)


def Rn(SWin, SWout, LWin, LWout):
    """Instantaneous net radiation [W m-2]

    Parameters
    ----------
    SWin : ee.Image, ee.Number
        Incoming shortwave radiation [W m-2]
    SWout : ee.Image, ee.Number
        Outgoing shortwave radiation [W m-2]
    LWin : ee.Image, ee.Number
        Incoming longwave radiation [W m-2]
    LWout : ee.Image, ee.Number
        Outgoing longwave radiation [W m-2]

    Returns
    -------
    ee.Image
    """
    return SWnet(SWin, SWout).add(LWnet(LWin, LWout))


def Rnd(Rn, hour_of_day, sunrise_hour, daylight_hours):
    """Daily average net radiation [W m-2]

    Parameters
    ----------
    Rn : ee.Image, ee.Number
        Instantaneous net radiation [W m-2]
    hour_of_day : ee.Image, ee.Number
    sunrise_hour : ee.Image, ee.Number
    daylight_hours : ee.Image, ee.Number

    Returns
    -------
    ee.Image

    Notes
    -----
    This is the average rate of energy transfer from sunrise to sunset in watts per square meter
    To get the total amount of energy transferred, factor seconds out of joules
    The number of seconds for which this average is representative is (daylight_hours * 3600).

    References
    ----------
    Verma et al, Bisht et al, and Lagouarde et al

    """
    return (
        Rn.multiply(1.6 / math.pi)
        .divide(hour_of_day.subtract(sunrise_hour).multiply(math.pi).divide(daylight_hours).sin())
    )
    # return Rn.expression(
    #     '1.6 * Rn / (pi * sin(pi * (hour_of_day - sunrise_hour) / daylight_hours)',
    #     {
    #         'Rn': Rn,
    #         'hour_of_day': hour_of_day,
    #         'sunrise_hour': sunrise_hour,
    #         'daylight_hours': daylight_hours,
    #         'pi': math.pi,
    #     }
    # )


def Rns(Rn, LAI, water_mask, KRN=0.6):
    """Net radiation of the soil [W m-2]

    Parameters
    ----------
    Rn : ee.Image
        Net radiation [W m-2]
    LAI : ee.Image
        Leaf area index
    water_mask : ee.Image
        Mask identifying water pixels
    KRN : float, optional

    Returns
    -------
    ee.Image
    """
    Rns = LAI.multiply(KRN).multiply(-1).exp().multiply(Rn)
    # Rns = Rn.expression('Rn * exp(-KRN * LAI)', {'Rn': Rn, 'KRN': KRN, 'LAI': LAI})

    return Rns.updateMask(water_mask.Not())


# TODO: Check if water_mask is needed since Rns is already masked
def Rnc(Rn, Rns, water_mask):
    """Net radiation of the canopy [W m-2]

    Parameters
    ----------
    Rn : ee.Image
        Instantaneous net radiation [W m-2]
    Rns : ee.Image
        Net radiation of the soil [W m-2]
    water_mask : ee.Image
        Mask identifying water pixels

    Returns
    -------
    ee.Image
    """
    return Rn.subtract(Rns).updateMask(water_mask.Not())


def W(WST, Td_C, U, SWnet, Rn, water_mask):
    """
    Water heat flux from AquaSEBS [W m-2]

    Parameters
    ----------
    WST : ee.Image
        Water surface temperature [C]
    Td_C : ee.Image
        Dew point temperature [C]
    U : ee.Image
        Wind speed [m/s]
    SWnet : ee.Image
        Net shortwave radiation [W m-2]
    Rn : ee.Image
        Instantaneous net radiation [W m-2]
    water_mask : ee.Image
        Mask identifying water pixels

    Returns
    -------
    ee.Image

    References
    ----------
    http://www.mdpi.com/2072-4292/8/7/583
    """
    W_MAX_PROPORTION = 1
    # W_MAX_PROPORTION = 0.999

    Tn = WST.subtract(Td_C).multiply(0.5)

    eta = WST.expression(
        "0.35 + 0.015 * water_surface_temperature + 0.0012 * (Tn ** 2)",
        {"water_surface_temperature": WST, "Tn": Tn}
    )

    S = U.multiply(3.3)

    beta = WST.expression(
        "4.5 + 0.05 * water_surface_temperature + (eta + 0.47) * S",
        {"water_surface_temperature": WST, "eta": eta, "S": S}
    )

    Te = SWnet.divide(beta).add(Td_C)
    W = Te.subtract(WST).multiply(beta)
    Wmax = Rn.multiply(W_MAX_PROPORTION)
    W = W.min(Wmax)
    W = W.updateMask(water_mask)

    return W


def G(Rn, fIPAR, Rns, W, water_mask=None, g_max_proportion=0.35):
    """Instantaneous soil heat flux [W m-2]

    Parameters
    ----------
    Rn : ee.Image
        Instantaneous net radiation
    fIPAR : ee.Image, ee.Number
        Fraction of intercepted photosynthetically active radiation
    Rns : ee.Image, ee.Number
        Net radiation of the soil [W m-2]
    W : ee.Image
        Water heat flux [W m-2]
    water_mask : ee.Image, optional
        Mask identifying water pixels
    g_max_proportion : float, optional
        Maximum proportion of soil heat flux out of net radiation to the soil

    Returns
    -------
    ee.Image
    """
    G = Rn.expression(
        'Rn * (0.05 + (1 - fIPAR) * 0.265)', {'Rn': Rn, 'fIPAR': fIPAR.clamp(0, 1)}
    )

    # Constrain soil heat flux to maximum allowed proportion of net radiation to the soil
    G = G.max(0).min(Rns.multiply(g_max_proportion))

    # Fill in water heat flux
    # G = G.where(water_mask, W)
    # G = G.where(water_mask.Not(), W)
    return Rn.multiply(0).add(G.unmask(0).add(W.unmask(0)))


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
    Ea_kPa : ee.Image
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


def fg(fAPAR, fIPAR):
    """Green canopy fraction

    Parameters
    ----------
    fAPAR : ee.Image, ee.Number
        Fraction of absorbed photosynthetically active radiation
    fIPAR : ee.Image, ee.Number
        Fraction of intercepted photosynthetically active radiation

    Returns
    -------
    ee.Image
    """
    return fAPAR.divide(fIPAR).clamp(0, 1)


def fM(fAPAR, fAPARmax):
    """Plant moisture constraint

    Parameters
    ----------
    fAPAR : ee.Image, ee.Number
        Fraction of absorbed photosynthetically active radiation
    fAPARmax : ee.Image, ee.Number
        Maximum fraction of absorbed photosynthetically activate radiation

    Returns
    -------
    ee.Image
    """
    return fAPAR.divide(fAPARmax).clamp(0, 1)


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
    Ta_C : ee.Image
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


def epsilon(delta):
    """Energy partitioning coefficient"""
    return delta.divide(delta.add(PSYCHROMETRIC_GAMMA))
    # return delta.expression(
    #     'delta / (delta + PSYCHROMETRIC_GAMMA)',
    #     {'delta': delta, 'PSYCHROMETRIC_GAMMA': PSYCHROMETRIC_GAMMA}
    # )


# TODO: Convert from expression
def LEc(Rnc, fwet, fg, fT, fM, epsilon):
    """Canopy transpiration [W m-2]

    Parameters
    ----------
    Rnc : ee.Image
        Net radiation of the canopy [W m-2]
    fwet : ee.Image, ee.Number
        Relative surface wetness [0-1]
    fg : ee.Image, ee.Number
        Green canopy fraction
    fT : ee.Image, ee.Number
        Plant temperature constraint
    fM : ee.Image, ee.Number
        Plant moisture constraint
    epsilon : ee.Image, ee.Number
        Energy partitioning coefficient

    Returns
    -------
    ee.Image
    """
    # LEc = (
    #     fwet.multiply(-1).add(1).multiply(PT_ALPHA).multiply(epsilon)
    #     .multiply(fg).multiply(fT).multiply(fM).multiply(Rnc)
    # )
    LEc = Rnc.expression(
        'PT_ALPHA * (1 - fwet) * fg * fT * fM * epsilon * Rnc',
        {
            'PT_ALPHA': PT_ALPHA,
            'fwet': fwet,
            'fg': fg,
            'fT': fT,
            'fM': fM,
            'epsilon': epsilon,
            'Rnc': Rnc,
        }
    )

    # # TODO: Convert this section if necessary
    # # CGM - Why would LEs be missing or nodata?  Is this step necessary?
    # # replace missing canopy transpiration with zero
    # LEc = LEc.updateMask(0)
    # LEc = np.where(np.isnan(LEc), 0, LEc)

    # floor canopy transpiration at zero
    return LEc.max(0)


# TODO: Convert from expression
def LEs(Rns, G, fwet, fSM, epsilon):
    """Soil evaporation [W m-2]

    Parameters
    ----------
    Rns : ee.Image
        Net radiation of the soil [W m-2]
    G : ee.Image, ee.Number
        Instantaneous soil heat flux [W m-2]
    fwet : ee.Image, ee.Number
        Relative surface wetness [0-1]
    fSM : ee.Image, ee.Number
        Soil moisture constraint
    epsilon : ee.Image, ee.Number
        Energy partitioning coefficient

    Returns
    -------
    ee.Image
    """
    return Rns.expression(
        '(fwet + fSM * (1 - fwet)) * PT_ALPHA * epsilon * (Rns - G)',
        {
            'fwet': fwet,
            'fSM': fSM,
            'PT_ALPHA': PT_ALPHA,
            'epsilon': epsilon,
            'Rns': Rns,
            'G': G,
        }
    ).max(0)


def LEi(Rnc, fwet, epsilon):
    """Interception evaporation [W m-2]

    Parameters
    ----------
    Rnc : ee.Image, ee.Number
        Net radiation of the canopy [W m-2]
    fwet : ee.Image, ee.Number
        Relative surface wetness [0-1]
    epsilon : ee.Image, ee.Number
        Energy partitioning coefficient

    Returns
    -------
    ee.Image
    """
    return Rnc.multiply(fwet).multiply(PT_ALPHA).multiply(epsilon).max(0)


def LE(LEc, LEi, LEs, PET, water_mask):
    """Instantaneous evapotranspiration (latent heat flux) [W m-2]

    Parameters
    ----------
    LEc : ee.Image
        Canopy transpiration [W m-2]
    LEi : ee.Image
        Interception evaporation [W m-2]
    LEs : ee.Image
        Soil evaporation [W m-2]
    PET : ee.Image
        Potential instantaneous latent heat flux [W m-2]
    water_mask : ee.Image
        Mask identifying water pixels

    Returns
    -------
    ee.Image
    """
    return PET.where(water_mask.Not(), LEc.add(LEi).add(LEs))


def EF(LE, Rn, G):
    """Evaporative fraction

    Parameters
    ----------
    LE : ee.Image
        Instantaneous evapotranspiration (latent heat flux) [W m-2]
    Rn : ee.Image
        Instantaneous net radiation [W m-2]
    G : ee.Image
        Instantaneous soil heat [W m-2]

    Returns
    -------
    ee.Image
    """
    return LE.divide(Rn.subtract(G))
    return LE.expression('LE / (Rn - G)', {'LE': LE, 'Rn': Rn, 'G': G})


def LEd(EF, Rnd):
    """Daily latent heat flux

    Parameters
    ----------
    EF : ee.Image
        Evaporative fraction
    Rnd : ee.Image
        Daily average net radiation

    Returns
    -------
    ee.Image
    """
    return EF.multiply(Rnd)


def PET(Rn, G, epsilon):
    """Potential instantaneous latent heat flux [W m-2]

    Parameters
    ----------
    Rn : ee.Image, ee.Number
        Instantaneous net radiation [W m-2]
    G : ee.Image, ee.Number
        Instantaneous soil heat [W m-2]
    epsilon : ee.Image
        Energy partitioning coefficient

    Returns
    -------
    ee.Image
    """
    return Rn.subtract(G).multiply(epsilon).multiply(PT_ALPHA)
    return Rn.expression(
        'PT_ALPHA * epsilon * (Rn - G)',
        {'PT_ALPHA': PT_ALPHA, 'epsilon': epsilon, 'Rn': Rn, 'G': G}
    )


def ET(LEd, daylight_hours):
    """Actual evapotranspiration [mm day-1]

    Parameters
    ----------
    LEd : ee.Image
        Daily latent heat flux
    daylight_hours : ee.Image, ee.Number

    Returns
    -------
    ee.Image
    """

    # Constant latent heat of vaporization for water
    # The number of joules of energy it takes to evaporate one kilogram
    latent_vaporization_joules_per_kg = 2450000.0

    return (
        LEd
        .multiply(daylight_hours.multiply(3600.0))
        .divide(latent_vaporization_joules_per_kg)
        .max(0)
    )


def ESI(LE, PET):
    """Evaporative Stress Index

    Ratio of instantaneous latent heat flux to potential latent heat flux

    Parameters
    ----------
    LE : ee.Image, ee.Number
        Instantaneous latent heat flux [W m-2]
    PET : ee.Image, ee.Number
        Potential instantaneous latent heat flux [W m-2]

    Returns
    -------
    ee.Image
    """
    return LE.divide(PET)
