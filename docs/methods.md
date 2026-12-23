# Depression-to-Inlet Runoff Routing

## Two independent GIS analyses

1. **Outlet assignment** starts from surveyed inlets and boundary exits, using the supplied crest elevations as seeds. A priority flood finds a filled surface for assignment. D8 follows the steepest downslope neighbor on this surface. On flats, breadth-first distances to routed cells break ties. If a reachable cell still lacks a D8 destination, it keeps its priority-flood owner. A disconnected component retains code zero. Assign each roof zone according to its discharge destination and report its area separately.
2. **Depression delineation** starts from the original elevations. D8 terminates at inlet cells, boundary exits or local pits. On a closed flat, one deterministic sink represents the flat. A diagonal cannot cut past a blocked orthogonal neighbor. The saddle between two cells has elevation equal to their higher ground elevation. The search orders ties by raster cell index. Merge two nonterminal units only when each selects the same lowest shared face. Recompute external contacts until no mutual pair remains. Follow the resulting primary graph to a terminal and verify that it is acyclic.

Optional terrain refinement is restricted to the union of each selected set of initial outlet areas. A reverse least-cost search expands from the outlets. A step of length L has cost L × (1 + 100 max(Δz, 0) + 0.01 |Δz|), where Δz is elevation change in metres toward the outlet. The penalty discourages uphill flow. These weights are an assignment heuristic. The routine uses supplied cell locations and refuses disconnected regions. It does not perform site-specific editing of survey points or polygon fringes.

The ground included in each analysis is identical. Outlet area inferred from filled terrain can differ from the sum of units draining along the primary graph. Inspect both maps and avoid conflating them. Unresolved ground may be inspected in either analysis. The raster simulator stops if a component is unresolved. Explicitly specify real exits or review the domain mask. The study archive retains the original compiled geometry, including closed storage where present.

For a unit, storage at stage h is V(h) = Σ aᵢ max(0, h − zᵢ), with cell area aᵢ and ground elevation zᵢ. The table uses the original ground elevations, before any sensitivity multiplier. A merged unit uses a single water surface and does not resolve internal gradients. The D8 contact fraction is the fraction of paved source cells whose local path encounters pervious ground before the first sink or terminal, excluding the terminal cell.

**Secondary connections.** With `infer_secondary` enabled, the raster builder screens adjacent resolved units. It uses a strict ordering by primary path length, sink elevation and index to enforce an acyclic network. The lowest eligible face to a different receiver is retained if its crest is at least the primary crest. The default face width is the raster cell size. Units draining directly to a terminal do not generate automatic secondary routes. A candidate is a topographic hypothesis. A feasible alternative may stay dry for an entire storm. Check ridges, curbs, barriers, multiple adjacent openings and flow directions. Use explicit routes when survey data support them.

## Event computation

**A and B.** For each cover class, retention S = 25,400/CN − 254 mm and initial abstraction Ia = 0.2 S. Cumulative runoff is zero up to Ia and (P − Ia)²/(P − Ia + S) thereafter. Differences between successive cumulative totals define interval runoff. A transfers the resulting volumes directly to the assigned outlets. B routes the local increments through the depression graph, including mapped roof connections and primary storage, without a second infiltration calculation. These are external CN calculations, distinct from the infiltration routines inside SWMM.

**C and D.** The model represents roof wetting, interception over pervious ground, pavement wetting and infiltration. The wetting limits are 0.3 mm for roofs, 2 mm for interception and a configurable pavement allowance. Prior five-minute evaporation depletes each store before each rain increment. A decaying rainfall index (48 h e-folding time) sets the initial capillary term ψ = 20 exp(−index/30) mm. These initial conditions are assumptions. No parameters are fitted during a run.

Soil conductivity is averaged over pervious cells of each initial component and converted to m/s. At each substep Δt, let K be conductivity and F the accumulated infiltration depth. The positive implicit infiltration increment is

```text
b = K Δt
capacity = 0.5 × [b − F + sqrt((F + b)² + 4 b ψ)]
```

Throughfall, the mapped pavement contact share and pervious downspout runon draw from the same available soil capacity. Remaining capacity, scaled by the inundated pervious fraction, can remove ponded water. Roof water arriving on pavement shares the remaining pavement wetting budget. Component-scale accounting approximates local contact. It cannot identify the exact path of every parcel of water.

**Travel.** New grids use D8 distance to the initial sink divided by cover-specific reference speed. Up to three ordered travel groups represent each cover class. Roof collection uses five equal-area time estimates and an explicit descent assumption. A power of −0.4 scales travel with equivalent intensity relative to 20 mm/h, bounded between 0.15 and 8.33. B uses rain intensity for initial release. C and D use generated runoff intensity. Packets are dispersed around nominal travel time with weights 1/6, 2/3, 1/6 and split between adjacent substeps. Transfers to a downstream unit or terminal enter the next substep. Time-step sensitivity matters for long chains. Study replay uses the original lag arrays.

**Spill controls.** B and C release storage above the primary crest during each update. D solves the storage balance implicitly by bisection. Each enabled route has Q = 1.45 W H^1.5 in SI units where H is positive head above the crest. On inlet routes the upper limit is 0.65 Aₒ sqrt(2 g H), with g = 9.81 m/s². Water that cannot leave stays in surface storage or uses another active outlet. Direct connections bypass surface capture. No downstream stage or surcharge feeds back to the surface calculation. This is a one-way model with lumped pools. Reverse surface exchange, 2D momentum, gutter hydraulics, time-varying blockage and tidal coupling are outside the formulation.

**Controls.** C → D1 changes the release law. D1 → D2 enables additional routes. D2 → D enables capture limits. Hold surface time step, forcing and inputs fixed. These are sequential, conditional contrasts. They need not give the same effects in another order. Comparing B to C changes several processes, including the loss formulation and collection times.

## Limits of portability

The source uses NumPy and in-memory arrays. Test memory and runtime before using a large DEM. The transferable raster builder has explicit, simplified distance, roof partition and spill-face rules. It is not a reconstruction of site-specific GIS cleanup, survey decisions or archived multi-face hydraulic geometry. Transferring equations to another location still requires independent evaluation. Inlet delivery and pipe depth have different physical units. Agreement with pipe levels alone cannot validate infiltration, surface routes, discharge, effective impervious area or flood extent.
