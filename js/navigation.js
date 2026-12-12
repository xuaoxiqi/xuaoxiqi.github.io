(() => {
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
