(() => {
    const page = document.querySelector('main.page-research');
    if (!page) return;

    const view = page.querySelector('.convection-view');
    const scene = view?.querySelector('.thermal-scene');
    if (scene?.pauseAnimations && 'IntersectionObserver' in window) {
        const toggle = view.querySelector('.convection-toggle');
        const reducedMotion = matchMedia('(prefers-reduced-motion: reduce)');
        let playing = !reducedMotion.matches;
        let visible = false;

        // One SVG timeline keeps the glider, particles and flow in sync across pauses.
        function syncMotion() {
            if (playing && visible && !document.hidden) {
                view.classList.add('animated');
                scene.unpauseAnimations();
            } else {
                scene.pauseAnimations();
            }
            toggle.classList.toggle('playing', playing);
            toggle.title = playing ? 'Pause animation' : 'Play animation';
            toggle.setAttribute('aria-label', toggle.title);
        }

        toggle.addEventListener('click', () => {
            playing = !playing;
            syncMotion();
        });
        reducedMotion.addEventListener('change', () => {
            playing = !reducedMotion.matches;
            syncMotion();
        });
        document.addEventListener('visibilitychange', syncMotion);
        new IntersectionObserver(([entry]) => {
            visible = entry.isIntersecting;
            syncMotion();
        }).observe(view);
        syncMotion();
        toggle.hidden = false;
    }

    const soaringFrame = page.querySelector('.thermal-soaring-frame');
    if (soaringFrame) {
        const buttons = page.querySelectorAll('.demo-ctrl button');
        for (const button of buttons) {
            button.addEventListener('click', () => {
                if (button.getAttribute('aria-pressed') === 'true') return;
                soaringFrame.src = button.dataset.src;
                for (const other of buttons) {
                    other.setAttribute('aria-pressed', String(other === button));
                }
            });
        }

        let sizeObserver;
        function fitSoaringFrame() {
            if (sizeObserver) sizeObserver.disconnect();
            let body;
            try {
                body = soaringFrame.contentDocument && soaringFrame.contentDocument.body;
            } catch {
                // Local file previews may have opaque origins; retain the scrollable fallback.
                return;
            }
            if (!body) return;
            const resize = () => {
                const height = Math.ceil(body.getBoundingClientRect().height);
                if (height > 0 && soaringFrame.style.height !== `${height}px`) {
                    soaringFrame.style.height = `${height}px`;
                }
            };
            resize();
            sizeObserver = new ResizeObserver(resize);
            sizeObserver.observe(body);
        }
        soaringFrame.addEventListener('load', fitSoaringFrame);
        fitSoaringFrame();
    }

    function setCount(target, selector, otherId) {
        const total = page.querySelectorAll(selector).length;
        document.querySelector('[data-count="' + target + '"]').textContent = total;
        if (otherId) document.getElementById(otherId).textContent = total;
    }
    setCount('projects', '.project-card');
    setCount('conferences-talks', '#conference-list > li', 'conference-total');
    setCount('seminars', '#seminar-list > li', 'seminar-total');
    const stats = page.querySelector('[data-conf-stats]');
    stats.querySelector('[data-stat="featured"]').textContent =
        page.querySelectorAll('#conference-list :is(.badge-invite, .badge-keynote)').length;
    stats.hidden = false;
    for (const group of page.querySelectorAll('.publisher-card')) {
        group.querySelector('.publisher-count').textContent = group.querySelectorAll('.journal-tag').length;
    }
    document.getElementById('journal-total').textContent = page.querySelectorAll('.journal-tag').length + ' journals';

    page.querySelectorAll('[data-start]').forEach(project => {
        if (new Date() < new Date(`${project.dataset.start}T00:00:00`)) return;
        const badge = project.querySelector('.status-badge');
        badge.textContent = 'Active';
        badge.classList.replace('badge-upcoming', 'badge-active');
    });

})();
