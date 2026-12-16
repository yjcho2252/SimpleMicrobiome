(() => {
  const refreshOutput = ".shiny-plot-output, .shiny-image-output, .plotly.html-widget-output, .girafe.html-widget-output";
  const plotOutput = `${refreshOutput}, .taxa-plot-stage .shiny-html-output, .shiny-html-output[data-loading-message]`;
  const renderedPlot = "img[src], canvas, .main-svg, .ggiraph-svg, [data-taxa-ready]";
  const refreshInput = `${refreshOutput}, .shiny-html-output`;
  const refreshing = new Map();
  let refreshFrame = null;

  function scheduleRefresh() {
    if (refreshFrame !== null || refreshing.size === 0) return;
    refreshFrame = requestAnimationFrame(() => {
      refreshFrame = null;
      for (const [output, state] of refreshing) {
        if (!output.isConnected) {
          finishRefresh(output);
          continue;
        }
        const plot = output.getBoundingClientRect();
        const area = output.closest("[data-plot-area]");
        const areaWidth = area && parseFloat(getComputedStyle(area).getPropertyValue("--plot-area-width"));
        // Use the width of the initial placeholder, or of the previous drawing for plots without one.
        const drawing = output.querySelector("img[src], .svg-container, canvas, .main-svg")?.getBoundingClientRect();
        const bounds = drawing?.width > 0 ? drawing : plot;
        const leftEdge = areaWidth > 0 ?
          area.getBoundingClientRect().left + area.clientLeft - area.scrollLeft : bounds.left;
        const rightEdge = areaWidth > 0 ? leftEdge + Math.min(areaWidth, area.clientWidth) : bounds.right;
        let left = Math.max(0, leftEdge);
        let top = Math.max(0, plot.top);
        let right = Math.min(document.documentElement.clientWidth, rightEdge);
        let bottom = Math.min(document.documentElement.clientHeight, plot.bottom);
        for (let parent = output.parentElement; parent; parent = parent.parentElement) {
          const style = getComputedStyle(parent);
          if (style.overflowX === "visible" && style.overflowY === "visible") continue;
          const rect = parent.getBoundingClientRect();
          if (style.overflowX !== "visible") {
            left = Math.max(left, rect.left + parent.clientLeft);
            right = Math.min(right, rect.left + parent.clientLeft + parent.clientWidth);
          }
          if (style.overflowY !== "visible") {
            top = Math.max(top, rect.top + parent.clientTop);
            bottom = Math.min(bottom, rect.top + parent.clientTop + parent.clientHeight);
          }
        }
        const visible = right > left && bottom > top;
        state.overlay.hidden = !visible;
        output.toggleAttribute("data-plot-refresh-visible", visible);
        if (visible) {
          Object.assign(state.overlay.style, {
            left: `${left}px`, top: `${top}px`,
            width: `${right - left}px`, height: `${bottom - top}px`
          });
        }
      }
    });
  }

  const refreshObserver = new ResizeObserver(scheduleRefresh);
  window.addEventListener("resize", scheduleRefresh);
  document.addEventListener("scroll", scheduleRefresh, true);
  document.addEventListener("shown.bs.tab", scheduleRefresh);

  function beginRefresh(output, awaitingValue = true) {
    if (output.closest("[data-quiet-plot-refresh]") || !output.querySelector(renderedPlot)) return;
    let state = refreshing.get(output);
    if (!state) {
      const template = document.getElementById("plot-status-template-loading");
      if (!template) return;
      const overlay = template.content.firstElementChild.cloneNode(true);
      const existing = output.closest(".taxa-plot-stage, .analysis-plot-stage, .heatmap-plot-stage");
      overlay.querySelector(".plot-status-text").textContent =
        output.closest("[data-loading-message]")?.dataset.loadingMessage ??
        existing?.querySelector(".plot-status[data-plot-status=loading] .plot-status-text")?.textContent ??
        output.closest(".analysis-run-results")?.querySelector(".analysis-run-queue-wait .plot-status-text")?.textContent ??
        "Preparing the plot. Please wait...";
      overlay.classList.add("plot-refresh-overlay");
      overlay.hidden = true;
      document.body.append(overlay);
      state = {overlay};
      refreshing.set(output, state);
      refreshObserver.observe(output);
    }
    if (awaitingValue) {
      state.detach?.();
      state.detach = null;
      state.expectedImage = null;
      state.awaitingWidget = false;
      state.awaitingValue = true;
    }
    scheduleRefresh();
  }

  function finishRefresh(output) {
    const state = refreshing.get(output);
    if (!state) return;
    state.detach?.();
    state.overlay.remove();
    output.removeAttribute("data-plot-refresh-visible");
    refreshObserver.unobserve(output);
    refreshing.delete(output);
  }

  function refreshPlots(container, pending) {
    const update = (output) => {
      if (pending) beginRefresh(output, false);
      else if (!refreshing.get(output)?.awaitingValue && !output.closest("[data-queue-pending]")) finishRefresh(output);
    };
    if (container.matches(refreshOutput)) update(container);
    else container.querySelectorAll(refreshOutput).forEach(update);
  }

  function finishDrawing(output) {
    const state = refreshing.get(output);
    state.awaitingValue = false;
    state.expectedImage = null;
    state.awaitingWidget = false;
    state.detach?.();
    state.detach = null;
    if (!output.closest("[data-queue-pending]")) finishRefresh(output);
  }

  function checkImage(output) {
    const state = refreshing.get(output);
    const image = output.querySelector("img");
    if (state?.expectedImage && image?.getAttribute("src") === state.expectedImage &&
        image.complete) finishDrawing(output);
  }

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
    scheduleRefresh();
  });
  Shiny.addCustomMessageHandler("analysis-queue-result-pending", ({id, pending}) => {
    const results = document.getElementById(id);
    if (!results) return;
    results.toggleAttribute("data-queue-pending", pending);
    refreshPlots(results, pending);
  });

  $(document)
    .on("shiny:outputinvalidated.plotRefresh", refreshInput, function (event) {
      if (event.target !== this) return;
      if (this.matches(refreshOutput)) beginRefresh(this);
      else refreshPlots(this, true);
    })
    .on("shiny:value.plotRefresh", refreshInput, function (event) {
      if (event.target !== this) return;
      if (!this.matches(refreshOutput)) {
        requestAnimationFrame(() => refreshPlots(this, false));
        return;
      }
      const state = refreshing.get(this);
      if (!state) return;
      if (event.value?.src) {
        state.expectedImage = event.value.src;
        requestAnimationFrame(() => checkImage(this));
      } else if (this.matches(".girafe.html-widget-output") && event.value) {
        state.awaitingWidget = true;
      } else if (this.matches(".plotly.html-widget-output") && event.value && this.on && this.removeListener) {
        state.awaitingWidget = true;
        const ready = () => {
          if (refreshing.get(this) === state && state.detach === detach) finishDrawing(this);
        };
        const detach = () => this.removeListener("plotly_afterplot", ready);
        state.detach?.();
        state.detach = detach;
        this.on("plotly_afterplot", ready);
      } else {
        finishRefresh(this);
      }
    })
    .on("shiny:unbound.plotRefresh", refreshInput, function (event) {
      if (event.target !== this) return;
      if (this.matches(refreshOutput)) finishRefresh(this);
      else this.querySelectorAll(refreshOutput).forEach(finishRefresh);
    });

  // girafe signals completion here, as does Plotly when it replaces its event emitter.
  document.addEventListener("plotlegend:widgetready", (event) => {
    const output = event.target;
    const state = refreshing.get(output);
    if (!state?.awaitingWidget) return;
    const detach = state.detach;
    requestAnimationFrame(() => {
      if (refreshing.get(output) === state && state.awaitingWidget && state.detach === detach) {
        finishDrawing(output);
      }
    });
  });

  for (const eventName of ["load", "error"]) {
    document.addEventListener(eventName, (event) => {
      if (!event.target.matches?.("img")) return;
      const output = event.target.closest(refreshOutput);
      if (output) checkImage(output);
    }, true);
  }

  $(document).on("shiny:error.analysisQueue", `${refreshInput}, .html-widget-output`, function (event) {
    if (event.target !== this) return;
    const types = event.error?.type ?? [];
    const pending = types.includes("analysis-queue-pending");
    const retained = this.matches(refreshOutput) ? this.querySelector(renderedPlot) :
      Array.from(this.querySelectorAll(refreshOutput)).some((output) => output.querySelector(renderedPlot));
    if (pending && retained) {
      if (this.matches(refreshOutput)) beginRefresh(this);
      else refreshPlots(this, true);
      event.preventDefault();
      return;
    }
    if (this.matches(refreshOutput)) finishRefresh(this);
    else this.querySelectorAll(refreshOutput).forEach(finishRefresh);
    if (!event.error?.message || !this.matches(plotOutput)) return;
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
