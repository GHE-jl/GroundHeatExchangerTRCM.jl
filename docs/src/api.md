# API reference

```@index
Modules = [GroundHeatExchangerTRCM]
```

## Exchangers, fluid and discretization

```@docs
AbstractExchanger
SingleUTube
DoubleUTube
Coaxial
StandingColumn
Casing
FluidProperties
TRCMSettings
```

## Outlet g-functions

```@docs
trcm
trcm_pairs
```

`outlet_gfunction(t, ex, ks, Cs, H, D, V̇, fluid; ...)` is documented with
[GroundHeatExchanger.jl](https://github.com/GHE-jl/GroundHeatExchanger.jl).

## Verification tools

Not exported (call them as `GroundHeatExchangerTRCM.name`).

```@docs
GroundHeatExchangerTRCM.delta_circuit
GroundHeatExchangerTRCM.transient_resistance
```
