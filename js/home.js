(() => {
    const art = document.querySelector('.hero-art');
    const figures = [...art.querySelectorAll('.hero-figure')];
    const counter = art.querySelector('.count');
    let active = 0;

    function show(index) {
        active = (index + figures.length) % figures.length;
        figures.forEach((figure, n) => { figure.hidden = n !== active; });
        counter.textContent = (active + 1) + ' / ' + figures.length;
    }

    // Start with the overview; the other slides are individual papers.
    if (figures.length > 1) {
        show(0);
        art.querySelector('.hero-controls').hidden = false;
        art.querySelector('.hero-prev').addEventListener('click', () => show(active - 1));
        art.querySelector('.hero-next').addEventListener('click', () => show(active + 1));
        art.addEventListener('keydown', event => {
            if (event.altKey || event.ctrlKey || event.metaKey) return;
            if (event.key !== 'ArrowLeft' && event.key !== 'ArrowRight') return;
            event.preventDefault();
            const inFigure = event.target.closest('.hero-figure');
            show(active + (event.key === 'ArrowRight' ? 1 : -1));
            if (inFigure) figures[active].querySelector('a').focus({ preventScroll: true });
        });

        let start;
        art.addEventListener('pointerdown', event => {
            if (event.pointerType === 'touch' && event.isPrimary && !event.target.closest('a,.hero-controls')) {
                start = event;
            }
        });
        art.addEventListener('pointercancel', () => { start = null; });
        art.addEventListener('pointerup', event => {
            if (!start || event.pointerId !== start.pointerId) return;
            const dx = event.clientX - start.clientX;
            const dy = event.clientY - start.clientY;
            start = null;
            if (Math.abs(dx) >= 40 && Math.abs(dx) > Math.abs(dy) * 1.5) show(active + (dx > 0 ? -1 : 1));
        });
    }

    // Keep a single SVG so that the gradients and markers always have unique IDs.
    const zoom = art.querySelector('.thermal-zoom');
    const diagram = zoom.querySelector('.thermal-scene');
    const detail = document.getElementById('thermal-detail');
    const viewport = detail.querySelector('.thermal-viewport');
    const languages = detail.querySelectorAll('button[lang]');
    const magnify = detail.querySelector('.thermal-magnify');
    zoom.addEventListener('click', () => {
        viewport.append(diagram);
        detail.showModal();
    });
    magnify.addEventListener('click', () => {
        magnify.setAttribute('aria-pressed', String(viewport.classList.toggle('magnified')));
    });
    detail.addEventListener('close', () => {
        zoom.prepend(diagram);
        viewport.classList.remove('magnified');
        magnify.setAttribute('aria-pressed', 'false');
    });
    detail.querySelector('.thermal-close').addEventListener('click', () => detail.close());
    for (const button of languages) {
        button.addEventListener('click', () => {
            detail.lang = button.lang;
            for (const option of languages) option.setAttribute('aria-pressed', String(option === button));
        });
    }

    // On phones, put research before external links in both reading and tab order.
    const small = matchMedia('(max-width: 760px)');
    const profiles = document.querySelector('.profiles');
    const sidebar = document.querySelector('.sidebar');
    function positionProfiles() {
        if (small.matches) document.querySelector('.main-content').after(profiles);
        else sidebar.append(profiles);
    }
    small.addEventListener('change', positionProfiles);
    positionProfiles();
})();
