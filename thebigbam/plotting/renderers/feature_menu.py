"""Browser-side feature hit testing, context menu and clipboard feedback."""

from bokeh.models import CustomJS

FEATURE_MENU_JS = """
    const view = cb_context.index.find_one(plot);
    if (view == null || view.el.dataset.thebigbamFeatureMenu) return;
    view.el.dataset.thebigbamFeatureMenu = 'ready';
    let menu = null;
    let feedback = null;
    let timer = null;
    const close = () => {
        menu?.remove();
        menu = null;
        document.removeEventListener('pointerdown', outside, true);
        document.removeEventListener('keydown', keydown, true);
        window.removeEventListener('blur', close);
        window.removeEventListener('scroll', close, true);
    };
    const outside = (event) => {
        if (!event.composedPath().includes(menu)) close();
    };
    const keydown = (event) => { if (event.key === 'Escape') close(); };
    const notify = (message, x, y) => {
        feedback?.remove();
        clearTimeout(timer);
        feedback = document.createElement('div');
        feedback.setAttribute('role', 'status');
        feedback.textContent = message;
        Object.assign(feedback.style, {
            position: 'fixed', left: Math.max(8, Math.min(x, innerWidth - 220)) + 'px',
            top: Math.max(8, y - 30) + 'px', background: '#333', color: 'white',
            padding: '5px 10px', borderRadius: '4px', zIndex: '10001',
            font: '13px sans-serif', pointerEvents: 'none',
        });
        document.body.appendChild(feedback);
        timer = setTimeout(() => { feedback?.remove(); feedback = null; }, 2000);
    };
    const fallbackCopy = (text) => {
        const input = document.createElement('textarea');
        input.value = text;
        Object.assign(input.style, {position: 'fixed', opacity: '0'});
        const previous = document.activeElement;
        document.body.appendChild(input);
        try {
            input.focus();
            input.select();
            if (!document.execCommand('copy')) throw new Error('Clipboard unavailable');
        } finally {
            input.remove();
            previous?.focus();
        }
    };
    const copy = async (text, x, y) => {
        close();
        try {
            if (navigator.clipboard?.writeText) {
                try { await navigator.clipboard.writeText(text); }
                catch (_) { fallbackCopy(text); }
            } else {
                fallbackCopy(text);
            }
            if (!view.is_destroyed) notify('Copied', x, y);
        } catch (_) {
            if (!view.is_destroyed) notify('Could not copy to clipboard', x, y);
        }
    };
    const open = (event) => {
        close();
        const bounds = view.canvas_view.el.getBoundingClientRect();
        const hit = view.renderer_views.get(renderer)?.hit_test({
            type: 'point', sx: event.clientX - bounds.left, sy: event.clientY - bounds.top,
        });
        if (hit == null || hit.indices.length === 0) return;
        event.preventDefault();
        event.stopImmediatePropagation();
        const row = hit.indices[hit.indices.length - 1];
        const data = renderer.data_source.data;
        menu = document.createElement('div');
        menu.setAttribute('role', 'menu');
        menu.setAttribute('aria-label', 'Feature actions');
        Object.assign(menu.style, {
            position: 'fixed', background: 'white', color: '#222', padding: '4px',
            border: '1px solid #ccc', borderRadius: '5px', zIndex: '10000',
            boxShadow: '0 2px 8px #0003', minWidth: '210px',
        });
        for (const [label, field, reason] of [
            ['Copy positions', 'positions', 'Positions unavailable'],
            ['Copy nucleotide sequence', 'nucleotide_sequence', 'Nucleotide sequence unavailable'],
            ['Copy protein sequence', 'protein_sequence', 'No stored protein sequence for this feature'],
        ]) {
            const button = document.createElement('button');
            button.type = 'button';
            button.setAttribute('role', 'menuitem');
            button.textContent = label;
            const text = data[field][row];
            button.disabled = !text;
            button.title = text ? '' : reason;
            Object.assign(button.style, {
                display: 'block', width: '100%', textAlign: 'left', padding: '7px 10px',
                border: 'none', borderRadius: '3px', background: 'transparent',
                color: button.disabled ? '#999' : '#222', font: '13px sans-serif',
                cursor: button.disabled ? 'default' : 'pointer',
            });
            button.onmouseenter = () => { if (!button.disabled) button.style.background = '#eee'; };
            button.onmouseleave = () => { button.style.background = 'transparent'; };
            button.onclick = () => copy(text, event.clientX, event.clientY);
            menu.appendChild(button);
        }
        document.body.appendChild(menu);
        const size = menu.getBoundingClientRect();
        menu.style.left = Math.max(4, Math.min(event.clientX, innerWidth - size.width - 4)) + 'px';
        menu.style.top = Math.max(4, Math.min(event.clientY, innerHeight - size.height - 4)) + 'px';
        document.addEventListener('pointerdown', outside, true);
        document.addEventListener('keydown', keydown, true);
        window.addEventListener('blur', close);
        window.addEventListener('scroll', close, true);
        menu.querySelector('button:not(:disabled)')?.focus();
    };
    view.el.addEventListener('contextmenu', open, true);
    view.removed.connect(() => {
        close();
        clearTimeout(timer);
        feedback?.remove();
        view.el.removeEventListener('contextmenu', open, true);
    });
"""


def attach_feature_menu(plot, renderer):
    callback = CustomJS(args=dict(plot=plot, renderer=renderer), code=FEATURE_MENU_JS, module=False)
    # Plots are created after Apply, so initialize on pointer entry rather than
    # DocumentReady (which has already fired). MouseMove also covers replacement
    # plots inserted beneath a stationary pointer.
    plot.js_on_event("mouseenter", callback)
    plot.js_on_event("mousemove", callback)
    plot.js_on_event("rangesupdate", callback)
