(() => {
  document.addEventListener("change", (event) => {
    const input = event.target;
    if (!event.isTrusted || !input.matches('.display-options-grid input[type="number"]')) return;

    const controls = input.closest("[data-plot-size-edit]");
    const value = input.valueAsNumber;
    // The spinner uses 50 px steps, while typed dimensions can be any whole pixel value.
    if (!controls || !Number.isInteger(value) || input.validity.rangeUnderflow || input.validity.rangeOverflow) return;

    const eventName = controls.dataset.plotSizeEdit;
    const revision = document.getElementById(eventName.replace(/_edit$/, "_revision")).value;
    if (!revision) return;
    window.Shiny.setInputValue(eventName, {
      axis: input.id.endsWith("_width") ? "width" : "height",
      value,
      revision
    }, { priority: "event" });
  });
})();
