import pytest
from bokeh.embed import file_html
from bokeh.layouts import column
from bokeh.models import Range1d, Spacer
from bokeh.resources import INLINE

from thebigbam.plotting.renderers.genome_tracks import GeneMapRenderer
from thebigbam.plotting.services.genome_tracks import AnnotationFeatureData, GeneMapData


@pytest.mark.browser
def test_feature_context_menu_copy_dismissal_and_plot_replacement(tmp_path):
    playwright = pytest.importorskip("playwright.sync_api")
    features = (
        AnnotationFeatureData(
            1, 10, 70, 1, "CDS", positions="ctg:10-70 (+)", nucleotide_sequence="ATGAAA", protein_sequence="MK"
        ),
        AnnotationFeatureData(2, 40, 60, -1, "gene", positions="ctg:40-60 (-)", nucleotide_sequence="TTTCAT"),
        AnnotationFeatureData(3, 80, 95, 1, "gene", positions="ctg:80-95 (+)"),
    )
    plot = GeneMapRenderer().render(GeneMapData("ctg", 100, features), 200, Range1d(1, 100))
    plot.width = 800
    plot.name = "gene-map-test"
    layout = column(Spacer(height=45), plot, name="test-layout")
    html = tmp_path / "gene-map.html"
    html.write_text(file_html(layout, INLINE))
    with playwright.sync_playwright() as runtime:
        browser = runtime.chromium.launch(headless=True)
        page = browser.new_page(viewport={"width": 1000, "height": 500})
        errors = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.add_init_script("""Object.defineProperty(navigator, 'clipboard', {configurable: true,
            value: {writeText: async (text) => {window.copied = text;}}});""")
        page.goto(html.as_uri())
        page.wait_for_function("window.Bokeh?.documents[0]?.is_idle")

        def point(row):
            return page.evaluate(
                """(row) => {
                const plot = Bokeh.documents[0].get_model_by_name('gene-map-test');
                const view = Bokeh.index.find_one(plot);
                const data = plot.renderers[0].data_source.data;
                const xs = data.xs[row], ys = data.ys[row];
                const bounds = view.canvas_view.el.getBoundingClientRect();
                return {x: bounds.left + view.frame.x_scale.compute((Math.min(...xs)+Math.max(...xs))/2),
                    y: bounds.top + view.frame.y_scale.compute((Math.min(...ys)+Math.max(...ys))/2)};
            }""",
                row,
            )

        def open_menu(row):
            position = point(row)
            page.mouse.move(position["x"], position["y"])
            page.mouse.click(position["x"], position["y"], button="right")
            page.get_by_role("menu", name="Feature actions").wait_for(timeout=5000)

        for label, expected in (
            ("Copy positions", "ctg:10-70 (+)"),
            ("Copy nucleotide sequence", "ATGAAA"),
            ("Copy protein sequence", "MK"),
        ):
            open_menu(0)
            page.get_by_role("menuitem", name=label, exact=True).click()
            page.wait_for_function("(text) => window.copied === text", arg=expected)
            assert page.get_by_role("status").inner_text() == "Copied"
            assert page.get_by_role("menu", name="Feature actions").count() == 0

        open_menu(1)
        assert page.get_by_role("menuitem", name="Copy protein sequence").is_disabled()
        page.get_by_role("menuitem", name="Copy nucleotide sequence").click()
        page.wait_for_function("window.copied === 'TTTCAT'")
        open_menu(2)
        assert page.get_by_role("menuitem", name="Copy nucleotide sequence").is_disabled()
        page.keyboard.press("Escape")
        assert page.get_by_role("menu", name="Feature actions").count() == 0
        open_menu(0)
        page.mouse.click(5, 5)
        assert page.get_by_role("menu", name="Feature actions").count() == 0

        # Clipboard API failures use the legacy path and report failed copies.
        page.evaluate("""() => {
            navigator.clipboard.writeText = async () => {throw new Error('denied');};
            document.execCommand = () => false;
        }""")
        open_menu(0)
        page.get_by_role("menuitem", name="Copy positions").click()
        page.wait_for_function("document.querySelector('[role=status]')?.textContent === 'Could not copy to clipboard'")
        page.evaluate("""() => {
            document.execCommand = () => {
                window.copied = document.querySelector('textarea').value;
                return true;
            };
        }""")
        open_menu(1)
        page.get_by_role("menuitem", name="Copy positions").click()
        page.wait_for_function("window.copied === 'ctg:40-60 (-)'")
        assert page.get_by_role("status").inner_text() == "Copied"

        # Removing/re-adding the plot mirrors Apply and must remove open menus
        # and allow the fresh view to register its own listeners.
        open_menu(0)
        page.evaluate("""() => {
            window.savedPlot = Bokeh.documents[0].get_model_by_name('gene-map-test');
            Bokeh.documents[0].get_model_by_name('test-layout').children = [];
        }""")
        page.get_by_role("menu", name="Feature actions").wait_for(state="detached")
        page.evaluate("""() => {
            Bokeh.documents[0].get_model_by_name('test-layout').children = [window.savedPlot];
        }""")
        page.wait_for_function("Bokeh.index.find_one(window.savedPlot) != null")
        open_menu(1)
        assert page.get_by_role("menuitem", name="Copy protein sequence").is_disabled()
        assert errors == []
        browser.close()
