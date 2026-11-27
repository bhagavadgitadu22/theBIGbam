"""Browser-side SVG downloads for plots in a shared toolbar."""

from bokeh.models import CustomAction, CustomJS


def svg_export_tool(plots):
    return CustomAction(
        icon="arrow_down_to_bar",
        description="Download editable SVG",
        callback=CustomJS(
            args={"plots": plots},
            code="""
                const namespace = "http://www.w3.org/2000/svg";
                const svg = document.createElementNS(namespace, "svg");
                let width = 0;
                let height = 0;

                try {
                    // Paint each live plot into a separate SVG layer using its
                    // current ranges, renderers, and dimensions. The track
                    // order comes from the grid, even when the gene map is sticky.
                    for (const plot of plots) {
                        if (!plot.visible) continue;
                        const view = Bokeh.index.find_one(plot);
                        if (view == null) throw new Error("Plot is still loading");
                        if (view.bbox.width === 0 || view.bbox.height === 0) continue;

                        const layer = view.export("svg", false);
                        const track = layer.canvas;
                        track.setAttribute("y", String(height));
                        svg.appendChild(track);
                        width = Math.max(width, layer.bbox.width);
                        height += layer.bbox.height;
                    }
                    if (height === 0) throw new Error("No visible tracks");

                    svg.setAttribute("width", String(width));
                    svg.setAttribute("height", String(height));
                    svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
                    const xml = new XMLSerializer().serializeToString(svg);
                    const url = URL.createObjectURL(new Blob([xml], {type: "image/svg+xml"}));
                    const link = document.createElement("a");
                    link.href = url;
                    link.download = "thebigbam.svg";
                    link.click();
                    setTimeout(() => URL.revokeObjectURL(url), 1000);
                } catch (error) {
                    console.error("SVG export failed", error);
                    alert(`Could not download SVG: ${error.message}`);
                }
            """,
        ),
    )
