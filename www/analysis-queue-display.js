(() => {
  const plotOutput = ".shiny-plot-output, .plotly.html-widget-output, .shiny-image-output, .taxa-plot-stage .shiny-html-output";
  const renderedPlot = "img[src], canvas, .main-svg, [data-taxa-ready]";

  // Status messages fill the plot area given by --plot-area-width/--plot-area-height.
  const setPx = (el, cssVar, value) => {
    const px = Number(value);
    if (value != null && px > 0) el.style.setProperty(cssVar, `${px}px`);
    else el.style.removeProperty(cssVar);
  };
  // Plots sized on the server (register_plot_area_size()).
  Shiny.addCustomMessageHandler("plot-area-size", ({id, width, height}) => {
    const el = document.getElementById(id);
    if (!el) return;
    setPx(el, "--plot-area-width", width);
    setPx(el, "--plot-area-height", height);
  });
  Shiny.addCustomMessageHandler("analysis-queue-result-pending", ({id, pending}) => {
    document.getElementById(id)?.toggleAttribute("data-queue-pending", pending);
  });

  $(document).on("shiny:error.analysisQueue", `${plotOutput}, .html-widget-output`, function (event) {
    if (event.target !== this || !event.error?.message) return;
    const types = event.error.type ?? [];
    const pending = types.includes("analysis-queue-pending");
    if (pending && (this.matches(renderedPlot) || this.querySelector(renderedPlot))) {
      event.preventDefault();
      return;
    }
    if (!this.matches(plotOutput)) return;
    // Shiny adds the output error class and renders its default message after dispatching this event.
    queueMicrotask(() => {
      if (this.classList.contains("shiny-output-error")) renderPlotStatus(this, event.error.message, types);
    });
  });

  // An output created by renderUI is given the last error on binding without a shiny:error event,
  // so convert Shiny's plain error text here as well.
  $(document).on("shiny:bound.analysisQueue", plotOutput, function (event) {
    if (event.target !== this || !this.classList.contains("shiny-output-error")) return;
    if (this.querySelector(".plot-status")) return;
    const types = [...this.classList]
      .filter((name) => name.startsWith("shiny-output-error-"))
      .map((name) => name.slice("shiny-output-error-".length));
    renderPlotStatus(this, this.textContent, types);
  });

  function renderPlotStatus(el, message, types) {
    // While an analysis is queued or running, plots show the same "Preparing" wording as taxa plots.
    // A wrapper's data-loading-message names the plot; otherwise a generic message is used.
    if (types.includes("analysis-queue-pending")) {
      message = el.closest("[data-loading-message]")?.dataset.loadingMessage ?? "Preparing the plot. Please wait...";
    }
    const state = types.includes("analysis-queue-pending") || types.includes("plot-status-loading") ? "loading"
      : types.includes("plot-status-error") || types.includes("analysis-failed") ? "error"
      : types.includes("plot-status-waiting") || types.includes("validation") ? "waiting" : "error";
    const template = document.getElementById(`plot-status-template-${state}`);
    if (!template) return;
    const status = template.content.cloneNode(true);
    status.querySelector(".plot-status-text").textContent = message;
    el.replaceChildren(status);
  }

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
