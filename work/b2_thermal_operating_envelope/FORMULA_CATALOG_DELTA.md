# Ergänzungsvorschlag zum Formelkatalog · Phase 6.2a

Die Nummern E01–E09 gelten lokal. Vollständige Ableitung und Voraussetzungen in [OPERATING_ENVELOPE_DERIVATIONS.pdf](OPERATING_ENVELOPE_DERIVATIONS.pdf). Die zentralen Dokumente bleiben unverändert.

Für feste Flugbedingungen $W$ sei $a=\mathrm{FAR}$, $z=(a,x)$, $\theta=(f_\eta,f_{\rm flow})^\top$ und $u=T_4$ die geregelte Totaltemperatur am Brennkammeraustritt. $F$ bezeichnet den Nettoschub, $q$ den Brennstoffmassenstrom. $F_{\rm req}$ ist je Sollpunkt fest. $T_\ell=2857\,{}^\circ\mathrm{R}$ ist eine Szenariovorgabe. Die folgenden Ableitungen gelten nur auf regulären glatten Teilstücken.

**E01 · Last und Matching** (Gl. 1–3). Für acht Residuen $G$ und reguläres $G_x$ gilt

$$
x_a=-G_x^{-1}G_a,\qquad
\frac{\mathrm d y}{\mathrm d a}=y_a-y_xG_x^{-1}G_a,\qquad
R=(T-u,G^\top)^\top=0.
$$

**E02 · Totale Antwort** (Gl. 4–5). Die implizite Funktion nach dem inneren Abgleich liefert für $v=u,\theta$

$$
D_v y=y_v-y_zR_z^{-1}R_v,\qquad
D_u F=\frac{\mathrm dF/\mathrm da}{\mathrm dT/\mathrm da}.
$$

**E03 · Getestetes Astmaximum** (Gl. 6–7). Bei erreichbarer Schranke, positiver Temperatur- und Schubsteigung nach FAR sowie keiner früher bindenden Modellgrenze gilt auf dem untersuchten Ast $I$

$$
F_{\max,I}=\mathcal F(\theta,T_\ell,W)
$$

mit $\mathcal F$ als vollständig abgeglichenem Schub. An einer anderen aktiven Grenze ist die Herleitung erneut durchzuführen.

**E04 · Vorzeichenbehaftete Reserven** (Gl. 8–9, 12). Aus $\mathcal F(\theta,T_{\rm req},W)=F_{\rm req}$ folgt

$$
M_T=T_\ell-T_{\rm req},\qquad
M_F=F_{\max,I}-F_{\rm req}=\int_{T_{\rm req}}^{T_\ell}D_u F\,\mathrm du.
$$

Die Integralform setzt eine stetige, stückweise glatte Verbindung auf demselben Ast voraus. Bei positiver Steigung haben beide Reserven dasselbe Vorzeichen.

**E05 · Normalen im Faktorraum** (Gl. 10–14).

$$
J_T=-\left.\frac{\mathrm d T_{\rm req}}{\mathrm d\theta}\right|_{F_{\rm req},W}
=\left.\frac{D_\theta F}{D_u F}\right|_{T_{\rm req}},\qquad
J_F=\left.D_\theta F\right|_{T_\ell}.
$$

Nur auf dem gemeinsamen glatten Nullrand folgt $J_F=(D_uF)J_T$ unmittelbar. Bei $J_{T,2}\ne0$ hat die Grenzkurve die Steigung $-J_{T,1}/J_{T,2}$. Für $\min(F_{\rm req},F_{\max,I})$ gilt am Übergang die Richtungsableitung $\min(0,J_Fv)$ in Richtung $v$.

**E06 · Verbrauch** (Gl. 15). Im zulässigen Inneren ist $J_q=D_\theta q-(D_u q)J_T$ am Bedarfspunkt. $\mathrm{TSFC}=q/F_{\rm req}$ bei konsistenten Einheiten. Bei Defizit entfällt der betriebliche Vergleich, am Rand sind zulässige einseitige Richtungen zu verwenden.

**E07 · Diagnosefehler** (Gl. 16–18, Vorschlag für 6.2b). Bei $g=(q,M_T,M_F)^\top$ und kleinem Schätzfehler mit Bias $b$ und Kovarianz $\Sigma$ gilt

$$
\Delta g\approx J_g\Delta\theta,\qquad
\mathrm E[\Delta g]\approx J_g b,\qquad
\operatorname{Cov}(\Delta g)\approx J_g\Sigma J_g^\top .
$$

Für eine Zeile $j$ enthält die Varianz den Term $2j_1j_2\rho\sigma_1\sigma_2$. Bei Auswahl nur zulässiger Fälle ändern sich die Momente.

**E08 · Endliche Interaktion** (Gl. 19). $I_{ij}=y_{ij}-y_{i0}-y_{0j}+y_{00}$ mit $y_{ij}=y(1-i/100,1-j/100)$. Alle vier Ecken müssen definiert sein. Angaben bei prozentualen Antworten sind Prozentpunkte.

**E09 · Einseitige Prüfung** (Gl. 19). $S_k^-=[y(\theta)-y(\theta-he_k)]/h$, $S_k^+=[y(\theta+he_k)-y(\theta)]/h$. Die Sekanten beziehen sich auf einen **steigenden** Faktor. Die Störung für einen Verlust ist negativ. Keine eindeutige Tangente an bewegten Kennfeldknoten.

Matching und implizite Differentiation sind etablierte Methoden. E03–E06 formulieren deren spezielle Anwendung auf diesen pyCycle-Zweig. [Quellen und Zuordnung](SOURCE_REGISTER_DELTA.md).
