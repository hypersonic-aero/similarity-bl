window.MathJax = {
  tex: {
    inlineMath: [["\\(", "\\)"]],
    displayMath: [["\\[", "\\]"]],
    processEscapes: true,
    processEnvironments: true,
    packages: {'[+]': ['cancel']}
  },
  loader: {
    load: ['[tex]/cancel']
  },
  options: {
    ignoreHtmlClass: ".*|",
    processHtmlClass: "arithmatex"
  }
};

// typeset the pages the theme shows after the first one (instant navigation). MathJax
// typesets the first page itself when it starts; typesetting it again here would also
// render the hidden MathML that MathJax adds for screen readers. For a later page, wait
// for MathJax to finish starting, clear the state of the previous page and typeset the new one.
let firstPage = true
document$.subscribe(() => {
  if (firstPage) {
    firstPage = false
    return
  }
  MathJax.startup.promise.then(() => {
    MathJax.startup.output.clearCache()
    MathJax.typesetClear()
    MathJax.texReset()
    return MathJax.typesetPromise()
  })
})
