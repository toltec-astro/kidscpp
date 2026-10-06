# Kidscpp architecture slides

The current deck is [Kidscpp native reduction](../kidscpp-native-reduction.md).
Edit that Markdown source, then rebuild its HTML and PDF exports. The shared
theme follows the Tolteca architecture deck. Diagrams remain editable Mermaid.

From this directory, with Node.js 22 or newer and a supported Chrome installed:

```sh
npm ci
npm run build -- ../kidscpp-native-reduction.md
npm run pdf -- ../kidscpp-native-reduction.md
npm run preview
```

Preview: <http://127.0.0.1:8871/kidscpp-native-reduction.html>.
The generated HTML also opens directly from disk and requires no network.
Arrow keys navigate; **O** opens the overview; **P** opens presenter mode;
**F** toggles fullscreen; a URL fragment such as `#5` selects a slide.
The contents slide supplies section links.

If Chrome is not discovered, append its executable path to the PDF command:

```sh
npm run pdf -- ../kidscpp-native-reduction.md \
  --browser-path '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome'
```

The lockfile pins Marp CLI 4.5.1, Marp Core 5.0.2 and beautiful-mermaid 1.1.3.
The configuration uses the full Core engine with a shared Mermaid renderer:
Arial/system fallbacks, explicit theme colors, and no generated Google Fonts
imports. Fonts, scripts and diagrams need no remote resources at viewing time.

Evidence and reproducible checks are documented in
[the companion note](../kidscpp-native-reduction-evidence.md). Browser screenshots
and local build outputs go into ignored `.qa/`; they are not presentation assets.
