from xml.etree import ElementTree

import pytest
from bokeh.embed import file_html
from bokeh.models import Range1d
from bokeh.plotting import figure
from bokeh.resources import INLINE

from thebigbam.plotting.composers.layout import assemble_grid


@pytest.mark.browser
def test_toolbar_downloads_current_tracks_as_one_vector_svg(tmp_path):
    playwright = pytest.importorskip("playwright.sync_api")
    x_range = Range1d(0, 10, name="shared-x")
    coverage = figure(height=170, x_range=x_range, title="Coverage", tools="xpan,save")
    coverage.line([0, 5, 10], [1, 2, 1], line_color="#aa2244")
    reads = figure(height=150, x_range=x_range, title="Reads", tools="xpan,save")
    reads.segment([3], [0], [7], [1], line_color="#1166bb")
    hidden = figure(height=120, visible=False, title="Hidden")
    hidden.line([0, 1], [0, 1])
    grid = assemble_grid([coverage, reads, hidden])
    html = tmp_path / "tracks.html"
    html.write_text(file_html(grid, INLINE), encoding="utf-8")

    with playwright.sync_playwright() as runtime, runtime.chromium.launch() as browser:
        page = browser.new_page(accept_downloads=True)
        page.goto(html.as_uri())
        page.wait_for_function("window.Bokeh?.documents[0]?.is_idle")
        button = page.get_by_title("Download editable SVG", exact=True)

        def download_svg():
            with page.expect_download() as event:
                button.click()
            assert event.value.suggested_filename == "thebigbam.svg"
            return ElementTree.parse(event.value.path()).getroot()

        full = download_svg()
        page.evaluate("""() => {
            const range = Bokeh.documents[0].get_model_by_name("shared-x");
            range.setv({start: 4, end: 6});
        }""")
        page.wait_for_function("Bokeh.documents[0].is_idle")
        zoomed = download_svg()

    ns = {"svg": "http://www.w3.org/2000/svg"}
    coverage_svg, reads_svg = zoomed.findall("svg:svg", ns)
    assert float(reads_svg.get("y")) == float(coverage_svg.get("height"))
    assert "Coverage" in "".join(coverage_svg.itertext())
    assert "Reads" in "".join(reads_svg.itertext())
    assert coverage_svg.findall(".//svg:path", ns)
    assert reads_svg.findall(".//svg:path", ns)
    assert not zoomed.findall(".//svg:image", ns)
    full_coverage = full.find("svg:svg", ns)
    assert [path.get("d") for path in coverage_svg.findall(".//svg:path", ns)] != [
        path.get("d") for path in full_coverage.findall(".//svg:path", ns)
    ]
