# Textbook and laboratory presentation

The root index is the reading path from particle dynamics to experimentally measured confinement. Each chapter opens with one governing or diagnostic mathematical object and a short physical reading. Planned chapters show theory without claiming that a corresponding solver exists.

- Use the shared `laboratory/assets/textbook.css` for responsive layouts, navigation, controls, figure captions and equation blocks.
- Use semantic native MathML with an accessible equation label. It works offline in current browsers without a CDN or renderer script. Keep long formulas in methodology notes; break a wide expression into short related equations where possible.
- Place the equation next to the relevant observable. Define symbols and units in the adjoining short explanation. Distinguish charge q from safety factor q by context, and temperature in kelvin from temperature in energy units.
- Use matched launch conditions, consistent plot colours and coordinate definitions, and clearly label normalisation, finite-time diagnostics and reference data. Do not equate conditional test-particle spreading with measured heat conductivity or confinement.
- Primary links open simulations and figures; solver code, numerical details and tests stay in secondary resource sections. New labs should link back to the relevant chapter and forward to the next physical concept.

The presentation layer must not alter numerical models; Julia remains the main numerical solver. Browser code is for rendering, interaction and lightweight model verification or diagnostic calculation.

Run `python test/textbook_presentation.py` to check equations, local links/anchors, chapter coverage and retained controls. Run `node --test test/orbit_laboratory.test.js test/thermal_analysis.js` for playback and numerical diagnostic regressions. Visual/browser checks are separate from these static checks.

## Chapter reader and interactive figures

The index is now a book overview and anchor-addressable chapter reader. The original chapters remain in the HTML, so direct links and no-JavaScript reading continue to work. A chapter begins with a physical question and conceptual prose, places selected equations in the line of argument, and uses an interactive figure to investigate a particular consequence. End with the physical takeaway and a named link to the next chapter.

Use the existing laboratory with an `embed=1&focus=...` query in a chapter figure; do not copy solvers into the textbook. `reader.js` loads inline figures lazily and resizes them using messages from the known frame window; `figure-embed.js` hides unrelated plots and presentation controls in embedded mode only. Standalone laboratories retain all plots, data loading, controls and source links. Focused figures are intentionally more selective than the standalone experiments. Provide a direct full-lab link as a fallback. No external assets or web server are required.

For regression checks run `python test/textbook_presentation.py` and `node --test test/textbook_reader.test.js test/orbit_laboratory.test.js test/thermal_analysis.js`. The reader tests exercise navigation, lazy mounting and frame messaging in a lightweight harness; visual browser verification remains separate.
