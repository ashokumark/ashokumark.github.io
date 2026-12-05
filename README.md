# Homepage of K. Ashok Kumar

Live at **https://ashokumark.github.io**. Plain HTML and CSS; there is nothing to build.

| File | What it is |
| --- | --- |
| `index.html` | Home: Figure 1, introduction, research interests, profiles, contact details, timeline, awards |
| `research.html` | Research themes, Theorems A and B, publications and manuscripts |
| `talks.html` | Talks, schools and workshops |
| `teaching.html` | Teaching |
| `style.css` | The design shared by all pages: colours, fonts, cards, buttons |
| `figure.js` | Computes Figure 1 in the visitor's browser |
| `cv.pdf` | CV |

## Editing

Open a page in this repository, click the pencil icon (**Edit this file**), make your changes and click
**Commit changes**. The live site updates within a minute or two.

- **Text** is ordinary HTML. Change the words between the tags.
- **Mathematics** (Home and Research pages): write LaTeX between `$...$` (inline) or `$$...$$` (display).
  KaTeX typesets it.
- **New paper**: in `research.html`, copy a whole `<li id="...">` … `</li>` block in the Publications list,
  paste it at the top of the list, and change the key (for example `AB26`) in both the `id` and the `[...]` label.
- **New talk**: in `talks.html`, copy one `<li>` … `</li>` line to the top of the list.
- **Page colours**: each page's background colour is set near the top of `style.css`, under "Page colours".
- **CV**: the CV links point to `cv.pdf`. To update it, click **Add file** → **Upload files** and upload the
  new version, also named `cv.pdf`; it replaces the old one.

## About Figure 1

The figure on the home page is computed in the visitor's browser. For the annulus
Ω_t = B₁(0) \ B̄₀.₃(t e₁), the Möbius map z = (ζ + a)/(1 + aζ) carries a concentric annulus ρ < |ζ| < 1 onto Ω_t,
and the torsion problem becomes −Δw = |dz/dζ|² with w = 0 on |ζ| = ρ and ∂w/∂n = 0 on |ζ| = 1.
That problem is solved with a cosine series in the angle (48 modes) and second-order finite differences in the radius
(120 intervals). The solver reproduces the exact radial solution at t = 0 (relative error 3 × 10⁻⁵ in T) and agrees
with an independent finite-element computation at t = 0.45 and t = 0.6 to four significant figures.

Fonts (Inter and JetBrains Mono) and KaTeX are loaded from the jsDelivr CDN with pinned versions.
