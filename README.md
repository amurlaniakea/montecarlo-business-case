# Monte Carlo Business Case Lab (VAN / TIR · NPV / IRR)

[![License: AGPL-3.0-or-later](https://img.shields.io/badge/License-AGPL--3.0--or--later-blue.svg)](LICENSE)

- **Demo en vivo / Live Demo:** https://amurlaniakea.github.io/montecarlo-business-case/
- **Autor / Author:** Pedro Sordo Martínez (`amurlaniakea`) — <amurlaniakea@gmail.com>

## 🇪🇸 Español — Modelo Cuantitativo (10.000 Escenarios)
- **Box-Muller:** A partir de $u_1, u_2 \sim \mathcal{U}(0,1)$, $z_0 = \sqrt{-2\ln u_1}\cos(2\pi u_2)$ y $z_1 = \sqrt{-2\ln u_1}\sin(2\pi u_2)$ generan normales estándar con recorte (*clipping*) en $\text{CAPEX}_s$, $\text{CF}_{1,s}$ y $g_s$.
- **VAN y TIR:** Para $t \in \{0,1,2,3,4\}$ con $\text{CF}_{t,s}$ descontados al $\text{WACC}$, $\text{VAN}_s = \sum_{t=0}^{4} \frac{\text{CF}_{t,s}}{(1+\text{WACC})^t}$; la $\text{TIR}_s$ resuelve $\sum_{t=0}^{4} \frac{\text{CF}_{t,s}}{(1+\text{TIR}_s)^t} = 0$ por bisección.
- **Stage-Gate (90k + 160k €):** Desembolsa hasta $90.000\text{ €}$ en el tramo inicial; si $\text{CF}_{1,s} < \mu_{\text{CF1}} - \sigma_{\text{CF1}}$, detiene el proyecto evitando los $160.000\text{ €}$ restantes (de un $\text{CAPEX}$ base de $250.000\text{ €}$) y corta la cola inferior de pérdida.

## 🇫🇷 Français — Modèle Quantitatif (10 000 Scénarios)
- **Box-Muller :** Avec $u_1, u_2 \sim \mathcal{U}(0,1)$, $z_0 = \sqrt{-2\ln u_1}\cos(2\pi u_2)$ et $z_1 = \sqrt{-2\ln u_1}\sin(2\pi u_2)$ produisent des lois normales centrées réduites avec bornage (*clipping*) sur $\text{CAPEX}_s$, $\text{CF}_{1,s}$ et $g_s$.
- **VAN et TRI :** Pour $t \in \{0,1,2,3,4\}$ actualisés au $\text{WACC}$, $\text{VAN}_s = \sum_{t=0}^{4} \frac{\text{CF}_{t,s}}{(1+\text{WACC})^t}$ ; le $\text{TRI}_s$ résout $\sum_{t=0}^{4} \frac{\text{CF}_{t,s}}{(1+\text{TRI}_s)^t} = 0$ par dichotomie.
- **Stage-Gate (90k + 160k €) :** Engage jusqu'à $90\,000\text{ €}$ à l'étape 1 ; si $\text{CF}_{1,s} < \mu_{\text{CF1}} - \sigma_{\text{CF1}}$, le projet s'arrête et économise les $160\,000\text{ €}$ suivants (sur un $\text{CAPEX}$ moyen de $250\,000\text{ €}$), plafonnant la perte extrême.

## 🇬🇧 English — Quantitative Model (10,000 Scenarios)
- **Box-Muller:** Given $u_1, u_2 \sim \mathcal{U}(0,1)$, $z_0 = \sqrt{-2\ln u_1}\cos(2\pi u_2)$ and $z_1 = \sqrt{-2\ln u_1}\sin(2\pi u_2)$ generate standard normals with domain clipping on $\text{CAPEX}_s$, $\text{CF}_{1,s}$, and $g_s$.
- **NPV and IRR:** Over $t \in \{0,1,2,3,4\}$ discounted at $\text{WACC}$, $\text{NPV}_s = \sum_{t=0}^{4} \frac{\text{CF}_{t,s}}{(1+\text{WACC})^t}$; $\text{IRR}_s$ solves $\sum_{t=0}^{4} \frac{\text{CF}_{t,s}}{(1+\text{IRR}_s)^t} = 0$ via bisection.
- **Stage-Gate (90k + 160k €):** Commits up to $90,000\text{ €}$ in gate 1; if $\text{CF}_{1,s} < \mu_{\text{CF1}} - \sigma_{\text{CF1}}$, it halts before spending the remaining $160,000\text{ €}$ (out of $250,000\text{ €}$ base $\text{CAPEX}$), capping severe downside loss.
