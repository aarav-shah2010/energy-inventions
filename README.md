# Four Energy Inventions

> **Live Demo:** [aarav-energy-inventions.vercel.app](https://aarav-energy-inventions.vercel.app) — Live 3D WebGL films & simulators


Four scroll-driven 3D Three.js films, interactive simulators, and Python physics models exploring practical student energy inventions:

- **Triage** — Six homes share small batteries over a single voltage-signaling wire so a medical oxygen concentrator stays powered during a 72-hour blackout (1,000 simulated storms).
- **Nightice** — An ice thermal battery that passively cools a bedroom through a heat-wave outage.
- **Loopback** — A copper shower mat that recovers drain heat.
- **Dead Zone** — A server rack door that locates and mitigates thermal hot spots.

## Run locally

```bash
# Serve the interactive 3D site
python3 -m http.server 8080 --directory site
# Open http://localhost:8080

# Run the Python physics simulations
python3 sim/sim.py
```

## License

MIT

---

Author: [Aarav Shah](https://github.com/aarav-shah2010) (`aarav-shah2010`)
