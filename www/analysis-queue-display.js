(() => {
  const resultOutput = ".shiny-plot-output, .html-widget-output, .taxa-plot-stage .shiny-html-output";
  const renderedPlot = "img[src], canvas, .main-svg, [data-taxa-ready]";

  Shiny.addCustomMessageHandler("analysis-queue-result-pending", ({id, pending}) => {
    document.getElementById(id)?.toggleAttribute("data-queue-pending", pending);
  });

  $(document).on("shiny:error.analysisQueue", resultOutput, function (event) {
    if (event.target !== this || !event.error?.type?.includes("analysis-queue-pending")) return;
    if (this.matches(renderedPlot) || this.querySelector(renderedPlot)) {
      event.preventDefault();
    }
  });

  const panel = document.getElementById("analysis_queue_panel");
  document.addEventListener("keydown", (event) => {
    if (event.key !== "Escape" || !panel?.open) return;
    if (panel.contains(document.activeElement)) panel.querySelector("summary").focus();
    panel.open = false;
  });
  document.addEventListener("click", (event) => {
    if (panel?.open && !panel.contains(event.target)) panel.open = false;
  });
})();
