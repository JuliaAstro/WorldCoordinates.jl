# Spectral coordinates

The spectral conversions of Paper III (Greisen et al. 2006) are [`redefine`](@ref) functors between the types of spectral coordinates: [`Frequency`](@ref), [`VacuumWavelen`](@ref),
[`AirWavelen`](@ref), [`RadialVelocity`](@ref), [`RadioVelocity`](@ref), [`Energy`](@ref), [`Wavenumber`](@ref), [`OpticalVelocity`](@ref), [`Redshift`](@ref), and [`Beta`](@ref). The
rest frequency or wavelength, which the conversions to and from the velocities need, is the third argument. The keys of the `NamedTuple` are those of [`spectralsymbol`](@ref).

```@example spectral
using WorldCoordinates

redefine(Frequency, VacuumWavelen)((ν = 1.42e9,))
```

```@example spectral
ν0 = 1.420405752e9
v = redefine(Frequency, RadialVelocity, ν0)((ν = 1.42e9,))
```

```@example spectral
inverse(redefine(Frequency, RadialVelocity, ν0))(v)
```

A value that has no conversion, e.g., a frequency of 0, or a velocity of the speed of light, is `NaN`:

```@example spectral
redefine(Frequency, VacuumWavelen)((ν = 0.0,))
```

[`derivative`](@ref), [`expS`](@ref), and [`logS`](@ref) are the functions of the non-linear algorithms of Paper III (the `-LOG` algorithms, and the chain rule through the vacuum
wavelength for the air wavelength), and [`n_air`](@ref) is the index of refraction of air of Eq. 65.
