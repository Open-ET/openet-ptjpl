import ee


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
