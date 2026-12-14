"""NIST liquid-water coefficients, cm²/g, energy in MeV.
https://physics.nist.gov/PhysRefData/XrayMassCoef/ComTab/water.html
"""
import numpy as np
ENERGY = np.array([.001,.0015,.002,.003,.004,.005,.006,.008,.01,.015,.02,.03,.04,.05,.06,.08,.1,.15,.2,.3,.4,.5,.6,.8,1,1.25,1.5,2,3,4,5,6,8,10,15,20])
MU = np.array([4078,1376,617.3,192.9,82.78,42.58,24.64,10.37,5.329,1.673,.8096,.3756,.2683,.2269,.2059,.1837,.1707,.1505,.137,.1186,.1061,.09687,.08956,.07865,.07072,.06323,.05754,.04942,.03969,.03403,.03031,.02770,.02429,.02219,.01941,.01813])
MU_EN = np.array([4065,1372,615.2,191.7,81.91,41.88,24.05,9.915,4.944,1.374,.5503,.1557,.06947,.04223,.03190,.02597,.02546,.02764,.02967,.03192,.03279,.03299,.03284,.03206,.03103,.02965,.02833,.02608,.02281,.02066,.01915,.01806,.01658,.01566,.01441,.01382])
MEV_PER_G_TO_GY = 1.602176634e-10

def coefficient(energy, table):
    """Log-log interpolation; never silently extrapolate."""
    e = np.asarray(energy, dtype=float)
    if np.any(~np.isfinite(e) | (e < ENERGY[0]) | (e > ENERGY[-1])):
        raise ValueError('Energy outside NIST range [0.001, 20] MeV')
    return np.exp(np.interp(np.log(e), np.log(ENERGY), np.log(table)))

def mu(energy, density=1.):
    if not np.isfinite(density) or density <= 0:
        raise ValueError('Density must be positive')
    return density * coefficient(energy, MU)

def mu_en(energy):
    return coefficient(energy, MU_EN)
