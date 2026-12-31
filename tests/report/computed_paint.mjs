// node tests/report/computed_paint.mjs <page.html>
// Prints JSON {label text: [{fill, stroke, fillOpacity}] per exon} as the browser paints them, so a test can check what
// the reader sees and not only the SVG attributes (the page CSS overrides presentation attributes; #381).
import { createRequire } from "node:module";
import { pathToFileURL } from "node:url";
const require = createRequire(import.meta.url);
const { chromium } = require("playwright");
const browser = await chromium.launch();
const page = await browser.newPage();
await page.goto(pathToFileURL(process.argv[2]).href);
const out = await page.evaluate(() => {
  const res = {};
  for (const g of document.querySelectorAll("svg.locus-fig g.gene")) {
    const label = g.querySelector(".gene-label");
    const key = label.textContent;
    res[key] = { label: getComputedStyle(label).fill, exons: [...g.querySelectorAll(".exon")].map(e => {
      const cs = getComputedStyle(e);
      return { fill: cs.fill, stroke: cs.stroke, fillOpacity: cs.fillOpacity, narrow: e.classList.contains("narrow") };
    }) };
  }
  return res;
});
console.log(JSON.stringify(out));
await browser.close();
