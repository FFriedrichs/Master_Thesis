# Wie gut beschreibt die lokale Ableitung die Folgen einer Fehldiagnose?

## H1 · Rest bei Halbierung der Störung

**Gestützt für 19 von 19 anwendbaren Kombinationen.** An sieben regulären Zentren prüfen wir die beiden signierten Reserven. Fünf Zentren erlauben zusätzlich einen gemeinsamen Verbrauchsvergleich. Die zwei wahren Defizite haben keinen Sollverbrauch unter der Temperaturgrenze. Das [Protokoll](PHASE62B_PROTOCOL.md) prüft die Ordnung der Annäherung. Es legt keine allgemein zulässige Fehlerhöhe fest.

Je Zentrum ergeben acht gerichtete Strahlen mit vier Radien drei benachbarte Größenvergleiche pro Strahl und Ausgabe. Der Rest ist die direkte Änderung abzüglich der vorab bestimmten Prognose. Von 504 möglichen Quotienten bleiben 358 auswertbar. Die 146 Ausschlüsse umfassen 74 mit fehlendem Verbrauchspaar, 16 mit offener Margenklassifikation, 18 mit Zellwechsel und 48 mit einer zu kleinen Restgröße. Zehn Paare tragen zwei Gründe. Die [Paartabelle](results/h1_pairs.csv) enthält beide Fallnummern, Beträge, Wiederholungsgrenze und alle Gründe.

![Median und Anzahl der auswertbaren Paare](figures/linearization_residuals.png)

Die [Mediane](results/h1.csv) liegen bei 3,953 bis 4,001 mit 6 bis 24 auswertbaren Paaren je Prüfung. Ein halbierter Fehler lässt also typischerweise etwa ein Viertel des Restes. An den beiden aktiven Zentren verlässt bei jedem auswertbaren Paar mindestens ein Endpunkt den aktiven Zustand. Dort ist **kein** Vergleich bei unverändertem Status möglich. An den übrigen Zentren bleiben die auswertbaren Paare bei der Zusatzprüfung ohne Statuswechsel erhalten. Die Aussage am Rand gilt für die signierten Reserven und für den Verbrauch auf der erreichbaren Seite. Der begrenzte Schub hat dort einen Knick.

### Wie groß können die Fehler werden?

Betragsmaxima über alle jeweils definierten Fälle. Direkte Folgen und zusätzliche Restfehler können ihr Maximum bei unterschiedlichen Störungen erreichen. Für jede Zelle, jeden Übergang und jede Versuchsgruppe stehen die Statistiken in [errors.csv](results/errors.csv).

| Auswahl | M_T in K | M_F in lbf | q in kg/s |
|---|---:|---:|---:|
| Direkte Folge, gesamter Versuch | 3,10609 | 116,8315 | 1,43561·10⁻³ |
| Rest der Richtungsfälle, gleiche Zelle | 0,003084 | 0,02527 | 9,382·10⁻⁷ |
| Rest der Richtungsfälle, Zellwechsel | 0,03974 | 1,18498 | 1,178·10⁻⁵ |
| Rest der Ensembles, gleiche Zelle | 0,006605 | 0,06236 | 1,975·10⁻⁶ |
| Rest der Ensembles, Zellwechsel | 0,23515 | 3,41533 | 5,168·10⁻⁵ |
| Rest REF, einseitig | 0,000547 | 0,02488 | 2,134·10⁻⁸ |

Bei STEIG_TEILLAST_control_105 wechselt die HPC-Drehzahlkoordinate der Bedarfsrechnung die Interpolationszelle. Hier liegen beide maximalen Reste für Temperatur und Verbrauch. Bei START_minus_140 wechselt die LPC-Rline in beiden Rechnungen. Dort liegt das Schubmaximum des Restes. Die größten Abweichungen liegen damit außerhalb der glatten H1-Auswahl. Die unterschiedlichen Störgrößen lassen aus diesem Vergleich allein keine isolierte Kausalwirkung des Wechsels ableiten.

## H3 · Gleiche Norm, andere Richtung

Für die thermische Normalenrichtung ergibt sich bei START ungefähr (0,98039 / 0,19707), bei STEIG_MITTEL (0,98042 / 0,19691). Die Tangente dreht diese Vektoren um 90 Grad. Eine Zunahme der Kapazität kann in erster Ordnung einen gleichzeitig zu niedrig geschätzten Effizienzfaktor in beiden Reserven kompensieren.

Am glatten Rand stimmen die Temperaturvorgaben von Bedarf und Grenze überein. Implizites Ableiten der festen Schubforderung ergibt dort $J_F=(D_{T_4}F_N)J_T$. Die Hebel betragen 37,6699 und 17,1650 lbf/K. Die jeweils größte absolute Komponentendifferenz der beiden Seiten, dividiert durch den Sollschub, beträgt 2,23·10⁻⁹ und 7,66·10⁻¹¹. Dies liegt unter 10⁻⁵. Damit liefern die Reserven lokal nur eine unabhängige Richtung für zwei Faktoren. Siehe [Herleitung, Gl. (9)–(11)](DIAGNOSTIC_TO_ENERGY_DERIVATIONS.pdf).

**Der direkte Größenvergleich stützt H3.** Die Tabelle enthält je Richtung den größeren Betrag aus beiden Vorzeichen bei Radius 0,0005. Alle acht gestörten Zustandspaare sind physikalisch gerechnet, auf dem geprüften Ast und in unveränderten Zellen.

| Zentrum | Reserve | Normal | Tangential | Verhältnis in % |
|---|---|---:|---:|---:|
| START | K | 0,499886 | 0,00001638 | 0,00328 |
| START | lbf | 18,82531 | 0,00060960 | 0,00324 |
| STEIG_MITTEL | K | 0,447008 | 0,00001823 | 0,00408 |
| STEIG_MITTEL | lbf | 7,67053 | 0,00030883 | 0,00403 |

Die direkte Prüfung in [h3.csv](results/h3.csv) verwendet alle vier signierten Differenzen je Reserve, einschließlich der Rohwerte bei uneindeutiger Nullzone. Beide Normalenverschiebungen führen je Zentrum in unterschiedliche Zustände, einmal ins Defizit und einmal zur positiven Reserve. **Die vier tangentialen Entscheidungen bleiben offen.** Die zusätzliche Auswertung mit vollständig klassifizierbarem Quartett (with_classification) ist deshalb am Hauptradius in allen vier Zeilen ergebnisoffen. Bei Ausfall der Astprüfung wäre schon der direkte Vergleich unvollständig. Der [Neustart](results/center_restart_check.csv) bestätigt die Klassen. Die kleinen Tangentialwerte sollten angesichts der Wiederholungsabweichungen nur in ihrer Größenordnung interpretiert werden.

![Verhältnis der direkten Folgen auf logarithmischer Skala](figures/directions.png)

Bei 0,00025 bleibt eine START-Entscheidung offen. Bei 0,001 sind beide Quartette vollständig klassifiziert und die Verhältnisse bleiben unter 0,009 %. Bei 0,002 bleibt STEIG_MITTEL unter 0,017 %. START bleibt beobachtet unter 0,013 %, doch der negative Normalenschritt START_edge_028 wechselt in beiden Modi die LPC-Rline-Zelle. Dieses Quartett ist für eine glatte Aussage gesperrt. Kein gemessener Quotient erreicht 10 %. Die Befunde erlauben keine Extrapolation auf beliebig große Fehler.

## Knickkontrolle

REF besitzt bei Wirkungsgradstörung und Schritt 0,00025 links und rechts thermische Steigungen von 655,45 und 579,12 K je Faktoreinheit. Auch die Schubsteigungen unterscheiden sich mit 7563,41 und 4828,33 lbf je Faktoreinheit deutlich. Die [lokale Prüfung](results/fd_REF.csv) verweigert die glatte Freigabe. Die 16 Achsenversuche verwenden die archivierten einseitigen Steigungen aus 6.2a. Zwölf führen zu Zellwechseln. Die Übereinstimmung der Klassen in diesem Vergleich begründet keine eindeutige Normale oder gemeinsame Ableitung am Knick.
