(() => {
    const page = document.getElementById('facilities');
    const number = n => n.toLocaleString('en-US');
    const put = (selector, value) => { page.querySelector(selector).textContent = value; };
    const segment = (name, value) => {
        page.querySelector('.segments .' + name).style.flexGrow = value;
    };

    const groups = {};
    for (const group of page.querySelectorAll('[data-group]')) {
        const cores = Array.from(group.querySelectorAll('.cores'), cell => Number(cell.textContent));
        const min = Math.min(...cores);
        const max = Math.max(...cores);
        const total = cores.reduce((sum, count) => sum + count, 0);
        groups[group.dataset.group] = { total, count: cores.length };
        group.querySelector('.range').textContent = min === max ? min : min + '–' + max;
        group.querySelector('.core-total').textContent = number(total);
        segment(group.dataset.group, total);
    }

    const { intel, amd, management } = groups;
    const compute = intel.total + amd.total;
    put('#total-cores', number(compute + management.total));
    put('#compute-cores', number(compute));
    put('#compute-intel-cores', number(intel.total));
    put('#compute-amd-cores', number(amd.total));
    put('#io-master-cores', number(management.total));
    put('#node-count span', (intel.count + amd.count) + ' compute nodes  /  ' +
        management.count + ' management & I/O nodes');
    page.querySelector('#node-count').hidden = false;

    // Sum the original estimates. Round once per display and preserve used + free = total.
    function capacity(total, used) {
        const tenths = Math.round(used * 10);
        const freeTenths = Math.round(total * 10) - tenths;
        const useHundredths = Math.round(used * 100) % 10 === 5 ||
            (used > 0 && tenths === 0) || (used < total && freeTenths === 0);
        const decimals = useHundredths ? 2 : 1;
        const scale = 10 ** decimals;
        const rounded = Math.round(used * scale);
        return {
            total: total.toFixed(1),
            used: (rounded / scale).toFixed(decimals),
            free: ((Math.round(total * scale) - rounded) / scale).toFixed(decimals),
            percent: (total ? 100 * used / total : 0).toFixed(1) + '%'
        };
    }

    let total = 0;
    let used = 0;
    let count = 0;
    for (const host of page.querySelectorAll('.storage-nodes details')) {
        const devices = new Set();
        let hostTotal = 0;
        let hostUsed = 0;
        for (const drive of host.querySelectorAll('.drive')) {
            const { device, size, used: percent } = drive.dataset;
            const estimate = Number(size) * Number(percent) / 100;
            const parts = capacity(Number(size), estimate);
            drive.querySelector('.capacity').textContent =
                size + ' TB = ' + parts.used + ' TB used + ' + parts.free + ' TB free';

            // Device paths are local to a host. Shared mounts never contribute to totals.
            if (!device || !drive.closest('.local') || devices.has(device)) continue;
            devices.add(device);
            hostTotal += Number(size);
            hostUsed += estimate;
        }

        const stats = capacity(hostTotal, hostUsed);
        host.querySelector('.drive-count').textContent = devices.size;
        host.querySelector('.host-total').textContent = stats.total;
        host.querySelector('.host-used').textContent = stats.used;
        host.querySelector('.host-free').textContent = stats.free;
        host.querySelector('.host-percent').textContent = stats.percent;
        const usage = host.querySelector('summary .usage');
        usage.style.setProperty('--used', stats.percent);
        usage.classList.toggle('busy', hostTotal > 0 && hostUsed / hostTotal >= 0.85);
        total += hostTotal;
        used += hostUsed;
        count += devices.size;
    }

    const storage = capacity(total, used);
    put('#total-size-display', storage.total);
    put('#storage-used', storage.used + ' TB');
    put('#storage-free', storage.free + ' TB');
    put('#storage-percent', storage.percent);
    put('#drive-count', count + ' ');
    segment('used', used);
    segment('free', total - used);
    page.querySelector('.cluster-overview').hidden = false;
    page.classList.add('ready');
})();
