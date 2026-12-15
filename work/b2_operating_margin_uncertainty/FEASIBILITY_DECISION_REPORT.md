# Welche Fehler führen zu falschen Betriebsentscheidungen?

Die **Diagnose** führt in 2 von 1080 Fällen zu falscher Freigabe und in 154 zu falscher Ablehnung. Die **Linearisierung** fügt in 1075 vergleichbaren Fällen keinen weiteren Klassenfehler hinzu. Fünf offene Vergleiche sperren dennoch die alleinige lineare Entscheidung in den betroffenen Randgruppen.

A bezeichnet die wahre Zulässigkeit, B die nichtlinear berechnete Zulässigkeit bei geschätzten Faktoren und C die lineare Prognose. In der Nullzone beider Reserven gilt die Grenze als aktiv und zulässig. Unterschiedliche Klassen der zwei signierten Reserven oder fehlende Verifikation lassen die Entscheidung offen. Die [vollständigen Matrizen](results/confusion.csv) enthalten alle neun Zellen je Vergleich, auch bei Häufigkeit null. Die Zeilen mit group = stratum unterteilen nach Flugpunkt, Reserve, Versuchsfamilie, Bias, s und ρ. Die Gruppe rays enthält zusätzlich Richtung und Radius. Die Gruppierungen beschreiben dieselben Versuche.

## Gelesen nach der jeweiligen Bezugsklasse

| Vergleich und Bezug | Prognose zulässig | Prognose Defizit | Prognose offen |
|---|---:|---:|---:|
| A→B, A zulässig | 617 | 154 | 5 |
| A→B, A Defizit | 2 | 302 | 0 |
| A→B, A offen | 0 | 0 | 0 |
| B→C, B zulässig | 619 | 0 | 0 |
| B→C, B Defizit | 0 | 456 | 0 |
| B→C, B offen | 5 | 0 | 0 |
| A→C, A zulässig | 622 | 154 | 0 |
| A→C, A Defizit | 2 | 302 | 0 |
| A→C, A offen | 0 | 0 | 0 |

A→B hat 919 Treffer. Die bedingten Fehlerraten betragen 2/304 = 0,66 % bei wahrem Defizit und 154/776 = 19,85 % bei wahrer Zulässigkeit. Die Anteile an allen Szenarien sind 0,19 % und 14,26 %. B→C hat 1075 Treffer. A→C hat 924 Treffer, weil C bei den fünf offenen B-Fällen jeweils die wahre Klasse trifft. Das löst die fehlende Verifikation gegenüber B nicht auf. Bedingte Raten ohne passende Bezugsklasse bleiben in der Tabelle leer.

![Fehler und offene Fälle je Betriebspunkt](figures/decisions.png)

## Welche Gruppen sind betroffen?

| Wahrer Bezug | N | FA A→B | FR A→B | Offen A→B und B→C | B→C mit FA oder FR |
|---|---:|---:|---:|---:|---:|
| START +5 °R | 152 | 0 | 2 | 0 | 0 |
| START aktiv | 152 | 0 | 72 | 3 | 0 |
| START −5 °R | 152 | 2 | 0 | 0 | 0 |
| STEIG_MITTEL +5 °R | 152 | 0 | 0 | 0 | 0 |
| STEIG_MITTEL aktiv | 152 | 0 | 72 | 2 | 0 |
| STEIG_MITTEL −5 °R | 152 | 0 | 0 | 0 | 0 |
| STEIG_TEILLAST | 152 | 0 | 0 | 0 | 0 |
| REF aktiv, Knick | 16 | 0 | 8 | 0 | 0 |

Unter den 320 aktiven wahren Fällen ergeben sich 160 positive Reserven, drei erneut aktive Fälle, 152 Defizite und fünf offene Schätzungen. Die Häufung falscher Ablehnungen folgt auch aus dem Versuchsaufbau. An der aktiven Grenze gehört der wahre Fall zur zulässigen Seite, obwohl eine beliebig kleine ungünstige Änderung die Grenze überschreiten kann.

**Beide falschen Freigaben** treten bei START −5 °R mit s = 0,002, positivem Normalenbias und u = v = +1 auf. Bei ρ = 0 ergeben sich +0,07137 K und +2,700 lbf (START_minus_119), bei ρ = +0,8 ergeben sich +0,22851 K und +8,646 lbf (START_minus_139). Tatsächlich fehlen jeweils 2,778 K und 104,832 lbf. Die beiden falschen Ablehnungen abseits des aktiven Rands liegen bei START +5 °R mit umgekehrten Vorzeichen des Bias und der beiden Stützstellen bei denselben Korrelationen.

**Die fünf offenen Fälle** sind tangentiale Störungen, bei START die Nummern edge_007, edge_014 und edge_015, bei STEIG_MITTEL edge_014 und edge_015. Beide Zahlen sind positiv. M_T liegt oberhalb von 10⁻⁵ °R bzw. 5,56·10⁻⁶ K, M_F innerhalb von ±10⁻⁷ des jeweiligen Sollschubs. Die Nullzonen unterscheiden sich nach Umrechnung mit dem lokalen Schubhebel. Es wäre irreführend, durch ein gemeinsames nachträgliches Band eine Übereinstimmung herzustellen.

## Sensitivität gegenüber der hypothetischen Gewichtung

| Gewicht FA zu FR | Verlust A→B | A→B je 1080 Fälle als Mittelwert | Verlust B→C | Offene B-Vergleiche |
|---|---:|---:|---:|---:|
| 1 zu 1 | 156 | 0,14444 | 0 | 5 |
| **5 zu 1** | **164** | **0,15185** | **0** | **5** |
| 10 zu 1 | 174 | 0,16111 | 0 | 5 |

Die Gewichte ändern allein die Bewertung. Jeder zusätzliche Gewichtspunkt erhöht die Summe um zwei. Das Verhältnis fünf zu eins ist eine hypothetische Forschungspräferenz ohne regulatorische oder empirische Kostenbasis. Offene Fälle stehen im Nenner und außerhalb der Treffer. Der formale Verlust enthält für sie keinen eigenen Term.

**Konsequenz für die Freigabe.** Die alleinige lineare Entscheidung bleibt am aktiven Rand ungesichert. Die betroffenen Richtungsgruppen sind bei START t mit Radius 0,00025 und 0,0005 sowie bei STEIG_MITTEL t mit 0,0005. In den anderen geprüften Gruppen tritt das Sperrkriterium B→C nicht ein. Dies erlaubt keine Verallgemeinerung über den Versuchsplan hinaus. Bei grenznaher Mehrdeutigkeit, Zellwechsel oder fehlender lokaler Ableitung sind Bedarf und T4-Grenze nichtlinear zu prüfen. Bleiben die Klassen widersprüchlich, bleibt auch die Entscheidung offen. Eine genauere physikalische Auswertung beseitigt die Unsicherheit der geschätzten Faktoren selbst nicht.
