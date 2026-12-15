# Vorschlag für den Formelkatalog · Phase 6.2b

Lokale Kennungen U01–U07. Bezüge in [Herleitung](DIAGNOSTIC_TO_ENERGY_DERIVATIONS.pdf) und [Quellenregister](SOURCE_REGISTER_DELTA.md). Der gemeinsame Katalog bleibt unverändert. Spaltenfolge Effizienzfaktor und Durchsatzfaktor. Die Ausgabezeilen haben die Einheiten kg/s, K und lbf je Faktoreinheit.

**U01 · Vollständige Ableitungen, Gl. (1)–(4).** Bei regulärem Matching, festem Flugzustand und festem Sollschub gilt mit abgeglichenem Schub $F$ und Verbrauch $q$

$$
D_v y=y_v-y_zR_z^{-1}R_v,\qquad
J_T=\left.\frac{D_\theta F}{D_uF}\right|_{T_{\rm req}},\quad
J_F=\left.D_\theta F\right|_{T_{\rm lim}},\quad
J_q=\left.(D_\theta q-D_uq\,J_T)\right|_{T_{\rm req}}.
$$

Hier ist $u$ die T4-Vorgabe in derselben Einheit wie die thermische Reserve. Bei einem in lbf/°R ausgegebenen Hebel ergibt Multiplikation mit 1,8 den Hebel in lbf/K. Auf die tatsächlichen Faktoränderungen wird keine weitere Prozentumrechnung angewendet.

**U02 · Fehlerarten, Gl. (5)–(8).** $\varepsilon=\hat\theta-\theta$ ist der Diagnosefehler. Für $g=(q,M_T,M_F)^T$ gilt

$$
D=g(\theta+\varepsilon)-g(\theta),\quad L=J_g\varepsilon,\quad R_{\rm lin}=D-L.
$$

Für $\varepsilon=rv$ mit Einheitsrichtung $v$ und zweimal stetig differenzierbarem $g_k$ gilt $R_{{\rm lin},k}=r^2v^TH_kv/2+o(r^2)$. Der Quotient bei Halbierung tendiert nur bei nichtverschwindendem quadratischem Term gegen vier.

**U03 · Normalen und Tangenten, Gl. (9)–(11).** Für $J_T\ne0$ am glatten Rand gilt

$$
n=J_T^T/\|J_T\|_2,\quad t=(-n_2,n_1)^T,\quad
J_F=(D_u F)J_T,\quad
Q_k(r)=\frac{\max_{a=\pm1}|D_k(art)|}{\max_{a=\pm1}|D_k(arn)|}.
$$

Damit ist $J_Ft=J_Tt=0$. Der Rang der beiden Margenzeilen ist eins. Die Umkehrung aus beiden Reserven auf zwei unabhängige Faktoren ist dort lokal unterbestimmt.

**U04 · Exakte Störungen, Gl. (12)–(14).** Für unabhängige, gleich gewichtete Vorzeichen $u,v$ ergibt $\varepsilon=b+s(u,\rho u+\sqrt{1-\rho^2}v)^T$ den Mittelwert $b$ und die Kovarianz $\Sigma=s^2\left(\begin{smallmatrix}1&\rho\\\rho&1\end{smallmatrix}\right)$. Auf dem vollständigen Träger sind die linearen Momente $J_g b$ und $J_g\Sigma J_g^T$. Für Zeile $j$ beträgt die Varianzdifferenz zwischen positiver und negativer Korrelation gleicher Stärke $4s^2|\rho|j_1j_2$.

**U05 · Auswahl, Gl. (15)–(16).** Bei ursprünglicher Masse $p_S=\sum_{i\in S}p_i>0$ gelten $w_i=p_i/p_S$, $\bar x_S=\sum w_ix_i$ und $C_S(x)=\sum w_i(x_i-\bar x_S)(x_i-\bar x_S)^T$. Für Verbrauch umfasst $S$ ausschließlich wahre und geschätzte zulässige Paare. Vergleich mit $J_g\bar\varepsilon_S$ und $J_g C_S(\varepsilon)J_g^T$. Keine Ausgabe bei leerer Menge.

**U06 · Entscheidung, Gl. (17)–(19).** A ist der wahre, B der geschätzte nichtlineare, C der geschätzte lineare Status. Für A→B und B→C getrennt $L_w=wN_{\rm FA}+N_{\rm FR}$ sowie $L_w/N$. Die Nullbänder betragen $10^{-5}/1{,}8$ K und $10^{-7}F_{\rm req}$ in lbf. In der Nullklasse gilt die Bedingung als aktiv und zulässig. Widerspruch oder fehlender Nachweis bleibt offen.

**U07 · Deskriptive Fehlermaße.** Für vergleichbare Fälle mit gleich gewichteten skalaren Fehlern $x_i$ sind $\mathrm{MAE}=\sum|x_i|/m$, $\mathrm{RMSE}=\sqrt{\sum x_i^2/m}$ und $\sigma=\sqrt{\sum(x_i-\bar x)^2/m}$. Die Fallzahl $m$ gehört zur jeweiligen Ausgabe. Die bedingte FA-Rate hat die Zahl der tatsächlichen Defizite im jeweiligen Bezug als Nenner, die FR-Rate die Zahl der zulässigen Fälle. Leere Bezugsklassen ergeben keine Rate.
