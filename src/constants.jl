"Speed of light in vacuum, in m/s"
const SPEED_OF_LIGHT = 299792458.0

"Planck constant, in J·s"
const PLANCK_CONSTANT = 6.62607015e-34

"Scale factor of the index of refraction of dry air. See Greisen et al. 2006, Sect. 4, Eq. (65)."
const REFRACTION_SCALE = 1e-6

"""
Empirical polynomial (in 1/λ², λ in micrometers) giving the index of
refraction of dry air at standard temperature and pressure, up to the
scale factor `REFRACTION_SCALE`.

See Greisen et al. 2006, Sect. 4, Eq. (65) (International Union of Geodesy
and Geophysics 1999).
"""
const REFRACTION_AIR = Polynomial((287.6155, 1.62887, 0.01360), :λ)
