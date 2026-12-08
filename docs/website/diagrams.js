// Only diagram pages need Mermaid. Keep the original text if the CDN is blocked.
(() => {
  const blocks = document.querySelectorAll("pre > code.language-mermaid");
  if (!blocks.length) return;
  const script = document.createElement("script");
  script.src = "https://cdn.jsdelivr.net/npm/mermaid@11.12.2/dist/mermaid.min.js";
  script.integrity = "sha384-1ggI9FC3CkghppRD/XCR4aD+jp4DxwXlJIW0wxhyTLNKuiZEW3c4BwcjKXl0iVAJ";
  script.crossOrigin = "anonymous";
  script.onload = async () => {
    mermaid.initialize({ startOnLoad: false, securityLevel: "strict", flowchart: { useMaxWidth: false } });
    for (const [index, code] of blocks.entries()) {
      try {
        const { svg } = await mermaid.render("diagram-" + index, code.textContent);
        const figure = document.createElement("figure");
        figure.className = "pipeline-diagram";
        figure.tabIndex = 0;
        figure.innerHTML = svg;
        code.parentElement.replaceWith(figure);
      } catch (error) {
        console.warn("Showing diagram source", error);
      }
    }
  };
  document.head.appendChild(script);
})();
