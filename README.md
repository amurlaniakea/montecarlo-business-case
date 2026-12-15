# Monte Carlo Business Case Lab (VAN / TIR · NPV / IRR)

[![CI](https://github.com/amurlaniakea/montecarlo-business-case/actions/workflows/ci.yml/badge.svg)](https://github.com/amurlaniakea/montecarlo-business-case/actions/workflows/ci.yml)
[![License: AGPL-3.0-or-later](https://img.shields.io/badge/License-AGPL--3.0--or--later-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25169698.svg)](https://doi.org/10.5281/zenodo.25169698)

- **Demo en vivo / Démo / Live demo:** https://amurlaniakea.github.io/montecarlo-business-case/
- **Autor / Auteur / Author:** Pedro Sordo Martínez (`amurlaniakea`) — <amurlaniakea@gmail.com> · [**MagoPredator** SPAIN](https://dev.to/magopredator)
- 🇪🇸 [Español](#-español) · 🇫🇷 [Français](#-français) · 🇬🇧 [English](#-english)

> Herramienta educativa. No es asesoramiento financiero. · Outil pédagogique, pas un conseil financier. · Educational tool, not financial advice.

## Modelo / Modèle / Model

Cuatro años, flujos anuales, WACC constante. Four years, annual cash flows, constant WACC.

| Variable | Distribución / Distribution | Recorte / Clipping |
|---|---|---|
| CAPEX | $\mathcal{N}(\mu_{\text{CAPEX}},\sigma_{\text{CAPEX}})$ | 10 000 – 5 000 000 (mín. 90 000 con Stage-Gate) |
| $\text{CF}_1$ | $\mathcal{N}(\mu_{\text{CF1}},\sigma_{\text{CF1}})$ | −150 000 – 3 000 000 |
| $g$ | $\mathcal{N}(\mu_g,\sigma_g)$ | −0,65 – 1,50 |

$$z_0=\sqrt{-2\ln u_1}\cos(2\pi u_2),\quad z_1=\sqrt{-2\ln u_1}\sin(2\pi u_2),\qquad u_1,u_2\sim\mathcal{U}(0,1)$$

$$\text{CF}_2=\text{CF}_1(1+g),\quad \text{CF}_3=\text{CF}_2(1+g),\quad \text{CF}_4=\text{CF}_3(1+g)$$

$$\text{VAN}=\sum_{t=0}^{4}\frac{\text{CF}_t}{(1+\text{WACC})^t},\qquad \text{TIR}=r\quad \text{tal que}\quad \sum_{t=0}^{4}\frac{\text{CF}_t}{(1+r)^t}=0$$

Por defecto las tres normales son **independientes**; opcionalmente se pueden correlacionar (CAPEX ↔ $\text{CF}_1$, CAPEX ↔ $g$, $\text{CF}_1$ ↔ $g$, de −0,9 a 0,9) con la factorización de Cholesky sobre las mismas normales base, así que los sliders siguen sin ruido de muestreo. Las combinaciones que no forman una matriz de correlación válida se rechazan. El mismo $g$ se aplica los tres años. Sin valor terminal ni impuestos.

## 🇪🇸 Español

Simulador de Monte Carlo (10.000 escenarios, cero dependencias) que estima la distribución del **VAN** y la **TIR** de un proyecto a 4 años y compara la decisión con una **opción real de abandono Stage-Gate**.

**Qué ofrece**
- KPIs: VAN determinista (todas las variables en su media), P10 / P50 / P90, P(VAN < 0), TIR base y TIR mediana, tabla de flujos y histograma interactivo.
- Sliders de todos los parámetros; las normales se generan una vez y se reutilizan (números aleatorios comunes), así que mover un slider deforma la distribución sin “ruido”. «Nueva simulación» vuelve a sortear.
- **Exportar CSV (10k):** descarga los flujos CF0–CF4, el VAN, la TIR y si hubo abandono de **cada uno** de los 10.000 escenarios (`scenario,npv_eur,irr_pct,cf0,cf1,cf2,cf3,cf4,abandoned`). Si un escenario no tiene TIR, la celda queda vacía.
- Interfaz en español, francés e inglés; tema claro/oscuro.

**Stage-Gate (90k + 160k €), tal como está implementado**
- Se desembolsan 90.000 € en el año 0 (o todo el CAPEX si es menor). Con Stage-Gate el CAPEX simulado no baja de 90.000 €.
- En el año 1 se observa $\text{CF}_1$ (el crecimiento $g$ sigue siendo incierto). Si $\text{CF}_1$ queda por debajo del umbral, se **abandona**: no se paga el 2.º tramo (CAPEX − 90.000 €, ≈160.000 € con el CAPEX medio) y $\text{CF}_2=\text{CF}_3=\text{CF}_4=0$. Si no, el 2.º tramo se paga **en el año 1**.
- **Regla de abandono** (selector en la interfaz):
  - *Umbral fijo* (por defecto): se abandona si CF₁ < μ − k·σ, con k = 1 por defecto y ajustable de 0 a 3.
  - *Óptima*: se continúa solo si el VAN esperado de seguir supera el pago del 2.º tramo (fórmula debajo). Con los parámetros por defecto el umbral es ≈51.088 €, más bajo que los 59.000 € de μ − σ.

```math
\text{continuar sii}\quad \text{CF}_1 \gt \frac{t_2}{d\cdot A},\qquad d=1+\text{WACC},\qquad A=\frac{E[1+g]}{d^{2}}+\frac{E[(1+g)^{2}]}{d^{3}}+\frac{E[(1+g)^{3}]}{d^{4}}
```

Los momentos de $g$ son los de la normal sin recortar (una aproximación cuyo error es < 2 % dentro de los rangos de la interfaz, y 0 con los parámetros por defecto). Con correlación, la regla condiciona en lo observado: un $\text{CF}_1$ bajo informa de un $g$ bajo si la correlación CF₁–g es positiva, y la decisión se toma por escenario.

**Efecto de la correlación (semilla 2026, regla óptima).** Con $\rho(\text{CF}_1,g)=0{,}6$ el umbral óptimo sube de 51.088 € a 56.384 € (con CAPEX medio) y el valor de la regla de abandono sobre solo diferir pasa de +5.017 € a +6.994 €: cuanto más correlacionados están, más información da $\text{CF}_1$ y más vale poder abandonar. El VAN medio también sube, porque $E[\text{CF}_1\cdot g]$ crece con la covarianza.

- La interfaz muestra la descomposición del valor del Stage-Gate: diferimiento del 2.º tramo + efecto de la regla de abandono, y cómo cambia P(VAN < 0).

**Cómo leer el efecto del Stage-Gate (importante).** Parámetros por defecto, semilla 2026:

| | VAN medio | P(VAN < 0) | Abandono |
|---|---|---|---|
| Sin Stage-Gate | 69.387 € | 27,2 % | — |
| Solo diferir el 2.º tramo al año 1 (sin abandono) | 83.965 € | 22,4 % | — |
| Stage-Gate, umbral fijo μ − σ | 86.419 € | 24,7 % | 15,6 % |
| Stage-Gate, regla óptima | 88.982 € | 22,7 % | 12,0 % |

La mayor parte de la mejora del VAN medio viene de **pagar 160.000 € un año más tarde** (≈14.578 € de media), no de la opción de abandono. El umbral fijo μ − σ abandona de más: mejora el P10 (−45.775 € frente a −70.817 € sin Stage-Gate) pero **sube** P(VAN < 0) respecto a solo diferir, porque los escenarios justo por debajo del umbral pasan a ser pérdida segura. La regla óptima añade ≈2.560 € de VAN medio sobre μ − σ, abandona menos y mejora el P10 (−41.594 €). Son cifras ilustrativas de una ejecución concreta; cambian con los parámetros y la semilla.

**Límites conocidos**
- La TIR mediana de pantalla y la del CSV se calculan sobre los 10.000 escenarios (antes, la de pantalla usaba 1 de cada 10, con un error mediano de 0,5 pp y máximo de 1,5 pp).
- La TIR se resuelve con Newton-Raphson y bisección de respaldo en [−98 %, 500 %]; sin cambio de signo en ese intervalo devuelve “N/A”.
- El recorte de colas altera ligeramente la media y la desviación efectivas respecto a los parámetros introducidos.

**Rendimiento medido.** El motor tarda ≈5–6 ms por simulación de 10.000 escenarios, con las 10.000 TIR incluidas (mediana de 300 ejecuciones en Node 22; depende del dispositivo). Exportar el CSV completo tarda ≈20–30 ms.

## 🇫🇷 Français

Simulateur Monte Carlo (10 000 scénarios, zéro dépendance) qui estime la distribution de la **VAN** et du **TRI** d'un projet sur 4 ans et compare la décision avec une **option réelle d'abandon Stage-Gate**.

- **KPI :** VAN déterministe, P10 / P50 / P90, P(VAN < 0), TRI de base et médian, tableau des flux, histogramme interactif.
- **Export CSV (10k) :** flux CF0–CF4, VAN, TRI et abandon de chacun des 10 000 scénarios.
- **Stage-Gate (90k + 160k €) :** 90 000 € engagés à l'année 0 ; à l'année 1, si $\text{CF}_1$ est sous le seuil, le projet est abandonné (2ᵉ tranche non payée, $\text{CF}_2=\text{CF}_3=\text{CF}_4=0$) ; sinon la 2ᵉ tranche (CAPEX − 90 000 €) est payée à l'année 1. Règle au choix : seuil fixe $\mu-k\sigma$ ($k=1$ par défaut, réglable) ou règle **optimale** (continuer seulement si la VAN espérée de la suite dépasse la 2ᵉ tranche ; seuil ≈ 51 088 € par défaut).
- **À retenir :** avec les paramètres par défaut, l'essentiel du gain de VAN moyenne vient du **report de 160 000 € d'un an**, pas de l'abandon. Le seuil fixe μ − σ abandonne trop (il améliore le P10 mais augmente P(VAN < 0) par rapport au simple report) ; la règle optimale fait mieux (tableau dans la section espagnole, graine 2026). L'interface affiche cette décomposition.
- **Limites :** CAPEX, $\text{CF}_1$ et $g$ indépendants par défaut (corrélations optionnelles par Cholesky) ; pas de valeur terminale ni d'impôts ; TRI médian calculé sur les 10 000 scénarios ; le TRI vaut « N/A » sans changement de signe dans [−98 %, 500 %].
- **Mesuré :** ≈ 5–6 ms pour 10 000 scénarios, TRI compris (médiane de 300 exécutions, Node 22 ; dépend de l'appareil).

## 🇬🇧 English

Monte Carlo simulator (10,000 scenarios, zero dependencies) that estimates the distribution of a 4-year project's **NPV** and **IRR** and compares the decision with a **Stage-Gate abandonment real option**.

- **KPIs:** deterministic NPV, P10 / P50 / P90, P(NPV < 0), base and median IRR, cash-flow table, interactive histogram.
- **Export CSV (10k):** CF0–CF4, NPV, IRR and abandonment flag for each of the 10,000 scenarios.
- **Stage-Gate (90k + 160k €):** €90,000 committed at year 0; at year 1, if $\text{CF}_1$ is below the threshold the project is abandoned (2nd tranche not paid, $\text{CF}_2=\text{CF}_3=\text{CF}_4=0$); otherwise the 2nd tranche (CAPEX − €90,000) is paid at year 1. Choose the rule: fixed threshold $\mu-k\sigma$ ($k=1$ by default, adjustable) or **optimal** (continue only if the expected NPV of continuing exceeds the 2nd tranche; threshold ≈ €51,088 by default).
- **Read this carefully:** with default parameters most of the mean-NPV gain comes from **paying €160,000 one year later**, not from abandonment. The fixed μ − σ threshold abandons too often (better P10, but higher P(NPV < 0) than deferral alone); the optimal rule does better (table in the Spanish section, seed 2026). The interface shows this decomposition.
- **Limits:** CAPEX, $\text{CF}_1$ and $g$ are independent by default (optional Cholesky correlations); no terminal value or taxes; the median IRR is computed over all 10,000 scenarios; IRR is “N/A” when there is no sign change in [−98%, 500%].
- **Measured:** ≈5–6 ms per 10,000-scenario run, IRRs included (median of 300 runs, Node 22; device-dependent).

## Uso local / Usage

```bash
git clone https://github.com/amurlaniakea/montecarlo-business-case.git
cd montecarlo-business-case
python3 -m http.server 8000      # abre http://localhost:8000 (los módulos ES no cargan con file://)
node --test tests/*.test.js      # tests deterministas, sin dependencias
```

## Estructura / Structure

- `index.html` — interfaz (ES/FR/EN), gráficos y exportación CSV; importa el motor.
- `src/montecarlo.js` — motor único (Box-Muller, flujos, VAN, TIR, percentiles, CSV), usado también por los tests.
- `tests/montecarlo.test.js` — tests del motor y del repositorio.
- `.github/workflows/` — `ci.yml` (Node 20 y 22) y `pages.yml` (despliega solo si los tests pasan).

## Referencias / References

Box, G. E. P. & Muller, M. E. (1958), *A Note on the Generation of Random Normal Deviates*. Dixit, A. K. & Pindyck, R. S. (1994), *Investment under Uncertainty*. (Los DOI están en la propia aplicación.)

## Cómo citar / Citation

DOI de concepto (todas las versiones; resuelve siempre a la última): [10.5281/zenodo.25169698](https://doi.org/10.5281/zenodo.25169698). Para fijar una versión concreta, usa su DOI en la [página de Zenodo](https://doi.org/10.5281/zenodo.25169698). GitHub ofrece “Cite this repository” a partir de [`CITATION.cff`](CITATION.cff). · Concept DOI (all versions, always resolves to the latest); pick a specific version's DOI on the Zenodo page to pin it.

```bibtex
@software{sordo_martinez_montecarlo_business_case_2026,
  author  = {Sordo Martínez, Pedro},
  title   = {Monte Carlo Business Case Lab (VAN / TIR · NPV / IRR)},
  year    = {2026},
  doi     = {10.5281/zenodo.25169698},
  url     = {https://github.com/amurlaniakea/montecarlo-business-case},
  license = {AGPL-3.0-or-later},
  note    = {Todas las versiones / all versions}
}
```

## Licencia / License

AGPL-3.0-or-later — ver [LICENSE](LICENSE).

© 2026 Pedro Sordo Martínez · [**MagoPredator** SPAIN](https://dev.to/magopredator)
