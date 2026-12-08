(() => {
  const selector = ".heatmap-plot-stage > .shiny-plot-output";
  const pending = new WeakMap();
  const sentBounds = new WeakMap();
  let boundsFrame;

  function updateBounds() {
    cancelAnimationFrame(boundsFrame);
    boundsFrame = requestAnimationFrame(() => {
      document.querySelectorAll("[data-heatmap-viewport]").forEach((stage) => {
        if (!stage.clientWidth) return;
        const panel = stage.closest(".plot-scroll-layout > div");
        const top = stage.getBoundingClientRect().top + (panel?.scrollTop ?? 0);
        const width = stage.clientWidth;
        const height = Math.max(300, Math.floor(document.documentElement.clientHeight - Math.max(0, top) - 16));
        const previous = sentBounds.get(stage);
        if (previous?.width === width && previous.height === height) return;
        Shiny.setInputValue(stage.dataset.heatmapViewport, {width, height});
        sentBounds.set(stage, {width, height});
      });
    });
  }

  $(document).on("shiny:connected.heatmapLoading", updateBounds);
  window.addEventListener("resize", updateBounds);
  document.addEventListener("shown.bs.tab", updateBounds);
  if (typeof ResizeObserver !== "undefined") {
    const boundsObserver = new ResizeObserver(updateBounds);
    document.querySelectorAll("[data-heatmap-viewport], .navbar, #analysis_queue_panel")
      .forEach((element) => boundsObserver.observe(element));
  }

  function updateAfterDraw(output) {
    const image = output.querySelector("img");
    const src = pending.get(output);
    if (src && image?.getAttribute("src") === src && image.complete && image.naturalWidth > 0) {
      output.parentElement.dataset.heatmapLoading = "false";
      pending.delete(output);
    }
  }

  $(document)
    .on("shiny:outputinvalidated.heatmapLoading", selector, function () {
      pending.delete(this);
      this.parentElement.dataset.heatmapLoading = "true";
    })
    .on("shiny:value.heatmapLoading", selector, function (event) {
      if (!event.value?.src) return;
      pending.set(this, event.value.src);
      setTimeout(() => updateAfterDraw(this), 0);
    })
    .on("shiny:error.heatmapLoading", selector, function () {
      pending.delete(this);
      this.parentElement.dataset.heatmapLoading = "false";
    });

  document.addEventListener("load", (event) => {
    if (!event.target.matches?.("img")) return;
    const output = event.target.closest(selector);
    if (output) updateAfterDraw(output);
  }, true);
})();
