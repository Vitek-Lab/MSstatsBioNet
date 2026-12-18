# Third-party JavaScript libraries

The `cytoscapeNetwork` htmlwidget bundles the following libraries so that it
renders without network access. Each is distributed under the MIT License.
Each library's folder holds its upstream `LICENSE` file, so the notice is
copied with the library when a widget is saved with
`htmlwidgets::saveWidget(selfcontained = FALSE)`.

The files are unmodified, except that a one-line license comment was added
at the top of `cytoscape-dagre.js`, which has no notice of its own, so that
the notice stays with the code when it is inlined into an HTML page.

| Library         | Version | File                                        | Source                                          | Copyright                                    |
|-----------------|---------|---------------------------------------------|-------------------------------------------------|----------------------------------------------|
| Cytoscape.js    | 3.32.0  | `cytoscape-3.32.0/cytoscape.min.js`         | https://github.com/cytoscape/cytoscape.js       | (c) 2016-2024 The Cytoscape Consortium        |
| cytoscape-dagre | 2.3.0   | `cytoscape-dagre-2.3.0/cytoscape-dagre.js`  | https://github.com/cytoscape/cytoscape.js-dagre | (c) 2016-2018, 2020 The Cytoscape Consortium  |
| dagre           | 0.8.5   | `dagre-0.8.5/dagre.min.js`                  | https://github.com/dagrejs/dagre                | (c) 2012-2014 Chris Pettitt                   |
| html2canvas     | 1.4.1   | `html2canvas-1.4.1/html2canvas.min.js`      | https://github.com/niklasvh/html2canvas         | (c) 2012 Niklas von Hertzen                   |

`dagre.min.js` is the dagre browser bundle. It also contains:

| Library  | License file                   | Source                            | Copyright                                                                                                                                       |
|----------|--------------------------------|-----------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------|
| graphlib | `dagre-0.8.5/LICENSE-graphlib` | https://github.com/dagrejs/graphlib | (c) 2012-2014 Chris Pettitt                                                                                                                    |
| lodash   | `dagre-0.8.5/LICENSE-lodash`   | https://github.com/lodash/lodash  | Copyright OpenJS Foundation and other contributors; based on Underscore.js, copyright Jeremy Ashkenas, DocumentCloud and Investigative Reporters & Editors |

The MIT License text, which the `LICENSE` files repeat with each copyright
notice, is:

## MIT License

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
