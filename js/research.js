(() => {
    const page = document.querySelector('#articlePost.page-research');
    if (!page) return;

    const soaringFrame = page.querySelector('.thermal-soaring-frame');
    if (soaringFrame) {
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

    function setCount(id, value) {
        const counter = document.getElementById(id);
        if (counter) counter.textContent = value;
    }

    function updateTalks(list) {
        const count = list.children.length;
        // CSS list-item counters can restart at zero for partially hidden reversed lists.
        Array.from(list.children).forEach((item, index) => {
            item.value = count - index;
        });
        setCount('count-research-' + list.dataset.confSection, count);
        if (list.dataset.confSection === 'seminars') {
            setCount('seminar-total', count);
            return;
        }
        setCount('conference-total', count);
        const stats = page.querySelector('[data-conf-stats]');
        stats.querySelector('[data-stat="featured"]').textContent =
            list.querySelectorAll('.badge-invite, .badge-keynote').length;
        stats.hidden = false;
    }

    setCount('count-research-projects', page.querySelectorAll('.project-card').length);
    page.querySelectorAll('.publisher-card').forEach(group => {
        group.querySelector('.publisher-count').textContent = group.querySelectorAll('.journal-tag').length;
    });
    setCount('journal-total', page.querySelectorAll('.journal-tag').length + ' journals');

    page.querySelectorAll('.archive-toggle').forEach(button => {
        const list = document.getElementById(button.getAttribute('aria-controls'));
        const limit = Number(button.dataset.preview);
        const label = button.dataset.label;
        let expanded = false;

        function render() {
            const count = list.children.length;
            button.hidden = count <= limit;
            button.setAttribute('aria-expanded', String(expanded));
            button.querySelector('span').textContent = expanded
                ? 'Show fewer ' + label
                : 'All ' + label + ' (' + count + ')';
            Array.from(list.children).forEach((item, index) => {
                item.hidden = !expanded && index >= limit;
            });
        }

        button.addEventListener('click', () => {
            expanded = !expanded;
            render();
            if (!expanded) button.scrollIntoView({ block: 'nearest' });
        });
        render();
        if (list.hasAttribute('data-conf-section')) {
            updateTalks(list);
            new MutationObserver(() => {
                updateTalks(list);
                render();
            }).observe(list, { childList: true, subtree: true, attributeFilter: ['class'] });
        }
    });

    page.querySelectorAll('[data-start]').forEach(project => {
        if (new Date() < new Date(`${project.dataset.start}T00:00:00`)) return;
        const badge = project.querySelector('.status-badge');
        badge.textContent = 'Active';
        badge.classList.replace('badge-upcoming', 'badge-active');
    });

})();
