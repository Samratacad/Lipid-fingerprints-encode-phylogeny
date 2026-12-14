"""Generate Table S16 from the manuscript's notation and operational definitions."""

from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from textwrap import wrap

terms = """Chains|18:2|An acyl chain with 18 carbons and two double bonds. This shorthand alone does not locate the double bonds.
Chains|PE 34:2|A phosphatidylethanolamine with 34 acyl carbons and two double bonds in total. Several chain pairs can give the same total.
Chains|16:0 / 18:2|Two acyl chains assigned to a lipid. The pair does not establish their positions on the backbone.
Chains|[M−H]−, [M+H]+, [M+NH₄]+|Deprotonated, protonated and ammonium-adduct ions of molecule M.
Chains|Bacterial-type lipids|Membrane lipids with bacterial chain pairs involving odd saturated chains or C17–C19 monounsaturated chains. These were separated from animal and protist profiles in Fig. 3.
Chains|PLFA|Phospholipid fatty acid. Conventional marker names identify comparison groups. Chain mass alone does not establish branching, cyclopropane structure or double-bond position.
Chains|i, a, cy, Me, ω|Iso, anteiso, cyclopropane, methyl and position counted from the methyl end in conventional fatty-acid names.
Classes|PC, PE, PG, PI, PS, PA|Phosphatidylcholine, phosphatidylethanolamine, phosphatidylglycerol, phosphatidylinositol, phosphatidylserine and phosphatidic acid.
Classes|CL, BMP|Cardiolipin and bis(monoacylglycero)phosphate. PG+BMP is a combined signal.
Classes|LPC, LPE, LPG, LPI, LPA|Lyso forms of PC, PE, PG, PI and PA, respectively.
Classes|SM, Cer, HexCer|Sphingomyelin, ceramide and hexosylceramide. Numbers after Hex indicate the number of hexose residues.
Classes|MGDG, DGDG, SQDG|Monogalactosyldiacylglycerol, digalactosyldiacylglycerol and sulfoquinovosyldiacylglycerol.
Classes|DGTS, OL|Diacylglyceryl trimethylhomoserine and ornithine lipids.
Classes|MG, DG, TG|Monoacylglycerol, diacylglycerol and triacylglycerol.
Classes|TG rich in 16:1|Positive-mode TG with 46–50 acyl carbons and one to three double bonds. This sum-composition group is distinct from a direct assignment of a 16:1 chain.
Classes|CE, WE, SiE|Cholesteryl esters, wax esters and sitosteryl esters.
Classes|AEG, DEG|Ether glycerolipid classes used in the soil analysis. See the class-level signals in Table S13.
Classes|FA, OAHFA|Free fatty acids and O-acylated hydroxy fatty acids.
Pools|Intact and phosphorus-free membranes|Intact membrane lipids are reported separately from phosphorus-sparing ornithine and betaine lipids.
Pools|Neutral storage, PHB|TG, sterol esters and wax esters form the neutral storage pool. Polyhydroxybutyrate is reported separately.
Pools|Turnover, stress and barriers|Turnover includes lyso lipids, DG and free FA. Stress and barrier lipids include oxylipins and hydroxy fatty acids.
Pools|Recalcitrant and sulfur lipids|Recalcitrant lipids include ceramides and hopanoids. Sulfur lipids include sulfated lipids and sulfonolipids.
Pools|Polar organic matter and aliphatic features|Unresolved features eluting before 6 min with mass defect below 0.35 were classed as polar organic matter. Other unresolved features were classed as aliphatic.
Measurements|LC–MS/MS, UHPLC|Liquid chromatography coupled to tandem mass spectrometry and ultra-high-performance liquid chromatography.
Measurements|POS, NEG|Positive and negative ionisation modes.
Measurements|m/z, RT, ppm|Mass-to-charge ratio, retention time and parts per million.
Measurements|DOM, SOM|Dissolved organic matter and soil organic matter.
Atlas|Analysis unit|One extract in one ionisation mode. Repeat injections of that extract are counted together.
Atlas|Quality set|Features detected in at least two analysis units from at least two acquisition batches after filtering.
Atlas|Per-mass set|Features measured in units with recorded dry mass, normalised by standard factor and mass. Used for lipidome distances and fingerprint analyses.
Atlas|IndVal|Indicator value combining specificity and detection frequency for a taxonomic group.
Atlas|SIMPER|Similarity percentages analysis. Features are ranked by their contribution to dissimilarity.
Atlas|SSU rRNA|Small-subunit ribosomal RNA. Evolutionary distance uses branch lengths along the path between taxa.
Methods|UPGMA|Unweighted pair group method with arithmetic mean. Clusters are joined using average distances.
Methods|PCoA|Principal coordinates analysis of a distance matrix.
Methods|Bray–Curtis similarity|One minus Bray–Curtis dissimilarity. Larger values indicate more similar profiles.
Methods|NNLS|Non-negative least squares. Coefficients in a linear fit are restricted to non-negative values.
Methods|EM, KL|Expectation–maximisation for reference recognition and Kullback–Leibler divergence for sparse soil mixture fitting.
Methods|TV|Total variation, calculated as half the sum of absolute differences between corresponding shares. Zero indicates exact agreement.
Methods|P, q|Test probability under the null and the multiple-testing adjusted P value. Benjamini–Hochberg adjustment is applied within the stated test family.
Methods|log2 fold change|Base-two logarithm of a ratio. A value of 1 denotes a doubling and −1 denotes a halving."""
if __name__ == "__main__":
    w = Workbook()
    s = w.active
    s.title = "Table S16"
    s.merge_cells("A1:C1")
    s["A1"] = "Table S16. Notation and definitions"
    s.append(["Category", "Notation", "Meaning in this study"])
    for row in terms.splitlines():
        s.append(row.split("|"))
    for col, width in zip("ABC", [22, 38, 92]):
        s.column_dimensions[col].width = width
    for i, r in enumerate(s, 1):
        for c in r:
            c.font = Font(
                name="Calibri",
                size=15 if i == 1 else 11,
                bold=i <= 2 or c.column == 2,
                color="FFFFFF" if i <= 2 else "16374A",
            )
            c.fill = PatternFill(
                "solid", fgColor="143249" if i == 1 else "196D71" if i == 2 else "E9F3F4" if i % 2 else "FFFFFF"
            )
            c.alignment = Alignment(wrap_text=True, vertical="center", indent=1)
        s.row_dimensions[i].height = (
            34 if i <= 2 else max(36, 17 * max(len(wrap(c.value, n)) for c, n in zip(r, [17, 29, 76])) + 10)
        )
    s.freeze_panes = "C3"
    s.auto_filter.ref = f"A2:C{s.max_row}"
    s.sheet_view.showGridLines = False
    s.sheet_properties.pageSetUpPr.fitToPage = True
    s.page_setup.orientation = "landscape"
    s.page_setup.fitToWidth = 1
    s.page_setup.fitToHeight = 0
    s.print_title_rows = "1:2"
    out = Path(__file__).resolve().parent.parent / "outputs"
    out.mkdir(parents=True, exist_ok=True)
    w.save(out / "Table_S16_notation.xlsx")
