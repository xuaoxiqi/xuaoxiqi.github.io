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

    // Pick once per visit, then leave the paper in place until the reader switches.
    if (figures.length > 1) {
        show(Math.floor(Math.random() * figures.length));
        art.querySelector('.hero-controls').hidden = false;
        art.querySelector('.hero-prev').addEventListener('click', () => show(active - 1));
        art.querySelector('.hero-next').addEventListener('click', () => show(active + 1));
        art.addEventListener('keydown', event => {
            if (event.altKey || event.ctrlKey || event.metaKey) return;
            if (event.key !== 'ArrowLeft' && event.key !== 'ArrowRight') return;
            event.preventDefault();
            const onCaption = event.target.closest('figcaption');
            show(active + (event.key === 'ArrowRight' ? 1 : -1));
            if (onCaption) figures[active].querySelector('a').focus({ preventScroll: true });
        });

        let start;
        art.addEventListener('pointerdown', event => {
            if (event.pointerType === 'touch' && event.isPrimary && !event.target.closest('a,button')) {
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

    const nav = document.getElementById('navBarTop');
    const menu = nav.querySelector('.menu-button');
    function expand(open) {
        nav.classList.toggle('expanded', open);
        menu.setAttribute('aria-expanded', String(open));
    }

    nav.classList.add('has-menu');
    menu.addEventListener('click', event => {
        const open = !nav.classList.contains('expanded');
        expand(open);
        if (open && event.detail === 0) nav.querySelector('#site-links a').focus();
    });
    matchMedia('(max-width: 965px)').addEventListener('change', () => expand(false));
    document.addEventListener('click', event => {
        if (!menu.contains(event.target)) expand(false);
    });
    nav.addEventListener('keydown', event => {
        if (event.key === 'Escape' && nav.classList.contains('expanded')) {
            expand(false);
            menu.focus();
        }
    });
    nav.addEventListener('focusout', event => {
        if (!nav.contains(event.relatedTarget)) expand(false);
    });
})();
