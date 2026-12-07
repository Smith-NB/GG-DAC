# Basic Structure Analysis

```@meta
CurrentModule = DAC
```

Various methods are available to analyse the structure and bonding present in a nanoparticle

\

# Interatomic Distance

```@docs
getDistances(coordinates::Matrix{Float64})i
```

\

# Adjacency Matrix (and bond list)

```@docs
getNeighbourList(coordinates::Matrix{Float64}, rcut::Float64)
```

\

# Centre of Mass

```@docs
getCentreOfCluster(coordinates::Matrix{Float64})
```

\

# Inclusion radius

```@docs

```
inclusionRadiusOfCluster(coords::Matrix{Float64})
```

