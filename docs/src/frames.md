# Frames and graphs

The transforms can be put in a graph of coordinate frames, as the pipeline of the Python package [gwcs](https://gwcs.readthedocs.io) is: a [`Frame`](@ref) is the metadata of a frame (a
name, the names of the axes, and the units), and a [`Graph`](@ref) has the frames as its nodes and the transforms as its edges. [`getgraph`](@ref), [`frames`](@ref),
[`framenames`](@ref), [`inputframe`](@ref), and [`outputframe`](@ref) read it.

The grism transforms of the slitless spectroscopy (`Grism`, [`Grating1D`](@ref), [`Grating3D`](@ref), [`Snell`](@ref), [`Sellmeier`](@ref), and [`SellmeierZemax`](@ref)) are composed with `∘` as the others.
