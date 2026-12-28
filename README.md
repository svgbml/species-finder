# Soortzoeker

Maakt Sanger-reads klaar voor een soortbepaling met BOLD of BLAST. Het knipt de slechte uiteinden en de primers weg, voegt forward en reverse samen en zegt wat je moet nakijken voordat je zoekt.

*English: prepares Sanger reads for species identification with BOLD or BLAST. It trims, merges both directions and tells you what to check first. The whole program is also in English: use the English button at the top right.*

<!-- screenshots:start -->
<picture><source media="(prefers-color-scheme: dark)" srcset="docs/screenshots/overview-dark.png"><img src="docs/screenshots/overview.png" alt="Het verzonnen voorbeeld, met het eerste monster open" width="1200"></picture>

<picture><source media="(prefers-color-scheme: dark)" srcset="docs/screenshots/tree-dark.png"><img src="docs/screenshots/tree.png" alt="De boom van de verzonnen monsters, met het verschil in procenten" width="1200"></picture>
<!-- screenshots:end -->

## Gebruiken

1. Download `Species-Finder.html` bij [Releases](../../releases/latest).
2. Dubbelklik op het bestand. Het opent in je browser.
3. Sleep je `.ab1`-bestanden in het venster, of plak een sequentie.
4. Kijk na wat gemarkeerd is, bewaar de FASTA en open BOLD of BLAST.

Installeren is niet nodig. Op het startscherm staat een verzonnen voorbeeld.

## Wat het kan

- `.ab1` en FASTA lezen, ook veel bestanden tegelijk. Heeft een `.ab1` geen basen, dan leest het die opnieuw uit de trace.
- Slechte uiteinden wegknippen (Mott, foutkans 2%) en 42 bekende primers herkennen, ook met een M13-staart.
- Forward en reverse aan de naam herkennen en samenvoegen. Je kunt zelf een ander paar kiezen.
- Zien welk gen het is: COI, cytochroom b, rbcL, matK, ITS, 12S of 16S.
- Waarschuwen voor stopcodons en een verspringend leesraam (mogelijk een pseudogen), dubbele pieken (mogelijk een mengsel), menselijk DNA en een te korte sequentie.
- Een boom tekenen van monsters met hetzelfde gen, met het verschil in procenten tussen elk paar. Je kunt de boom bewaren voor MEGA of FigTree en de verschillen als tabel.
- FASTA bewaren per monster of van alles samen, en een overzicht als CSV.
- BLAST openen met de sequentie al ingevuld. Bij BOLD upload je de FASTA zelf.

## Internet en updates

Je bestanden blijven op je eigen computer. Zodra je een bestand opent, blokkeert de browser elke verbinding van het programma. Pas als je op *BLAST openen* klikt, gaat die ene sequentie naar NCBI. Het programma kijkt hoogstens één keer per dag bij GitHub of er een nieuwe versie is; uitzetten kan bij *Uitleg*. Met *Bijwerken* vervangt het zichzelf in Chrome en Edge. In andere browsers download je zo het nieuwe bestand.

## Waar je op moet letten

- Het programma bepaalt zelf geen soort. Dat doen BOLD en BLAST, met hun eigen database.
- Niet elk pseudogen heeft een stopcodon of een verspringend leesraam. Geen waarschuwing is dus geen bewijs.
- De boom laat gelijkenis in één gen zien en bewijst geen verwantschap. Hij is gemaakt met neighbour joining op ongecorrigeerde verschillen. Hoe zeker een tak is (bootstrap), wordt niet berekend. Basen met een kwaliteit onder 20 en gaten tellen niet mee.
- ITS wordt alleen herkend als het stuk 5.8S erin zit. 12S en 16S worden met de mens vergeleken, dus die van ongewervelde dieren worden vaak niet herkend.
- Bedoeld voor studie en oefening. Zaakonderzoek vraagt om gevalideerde software.

## Waarop het is getest

- 22 openbare `.ab1`-bestanden van 11 waterjuffers ([Ph-IRES](https://github.com/ph-ires/workshop_data-analysis)): alle elf herkend als COI, de reverse reads omgedraaid en de read die de makers zelf slecht noemden niet gebruikt.
- Twee van die juffers zijn op 27 december 2026 met BLAST gezocht (database core_nt): beide 100% gelijk aan *Ischnura aurora*, de soort die de makers ook noemen ([MH449988.1](https://www.ncbi.nlm.nih.gov/nuccore/MH449988.1)). De knop *BLAST openen* vult de sequentie daar in.
- Openbare sequenties: COI van 233 vogels, 11 mieren en 4 watervlooien, 31 keer rbcL en 31 keer matK, alle goed herkend. Van 76 schimmels met ITS werden er 75 herkend.
- Nagebootste leesfouten: in 60 van de 60 sequenties werd de ontbrekende of extra base gevonden, meestal op 1 base nauwkeurig en hoogstens 10 ernaast. 60 gave genen gaven geen vals alarm.
- De boom: bij 231 vogels, 31 planten (rbcL), 12 planten (matK), 30 schimmels en 9 mieren gaf [Biopython](https://biopython.org/) uit dezelfde verschillen dezelfde takken. De elf waterjuffers van één soort verschillen hoogstens 0,35%.
- Niet getest: BOLD zelf, `.ab1`-bestanden van rbcL, matK of ITS, en Firefox en Safari.

## Bronnen

- [BOLD Identification Engine](https://id.boldsystems.org/) en de [BOLD FAQ](https://boldsystems.org/resource-hub/faq/) (180 bp of langer)
- Primers en de grens van 97%: [Staats et al. 2016](https://doi.org/10.1007/s00216-016-9595-8)
- Pseudogenen: [Song et al. 2008](https://doi.org/10.1073/pnas.0803076105)
- ITS: [Schoch et al. 2012](https://doi.org/10.1073/pnas.1117018109) en de primers van [UNITE](https://unite.ut.ee/primers.php)
- De boom: neighbour joining van [Saitou & Nei 1987](https://doi.org/10.1093/oxfordjournals.molbev.a040454), zonder correctie volgens [Srivathsan & Meier 2012](https://doi.org/10.1111/j.1096-0031.2011.00370.x)
- Plantprimers: [MEBarcoding 2020](https://doi.org/10.1038/s41598-020-64919-z)
- Referenties: mens [NC_012920.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1), zandraket [NC_000932.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_000932.1)

## Voor ontwikkelaars

Het is gewoon JavaScript, omdat het programma dan zonder installatie als één bestand opent en de `.ab1`-lezer van [Sanger Rebasecaller](https://github.com/svgbml/sanger-rebasecaller) (`basecall.js`) er al was. Er zijn geen dependencies. `calc.js` bevat het rekenwerk, `tree.js` de boom, `references.js` de genen en primers, `app.js` de interface, `text.js` de teksten en `example.js` het verzonnen voorbeeld. `style.css` bepaalt het uiterlijk. De bestanden die met `kit` beginnen zijn in elke tool uit [tool-starter](https://github.com/svgbml/tool-starter) hetzelfde.

```
node --test       # tests
node build.js     # maakt dist/Species-Finder.html
node look.js      # opent het programma in een browser en maakt schermafbeeldingen (heeft Playwright nodig)
```

Nieuwe versie uitbrengen: verhoog `version` in `tool.js` en start bij *Actions* de workflow *Release*. Die maakt de release en zet het programma op de branch `program`, waar de updater kijkt. De updater werkt alleen als de repository openbaar is.
