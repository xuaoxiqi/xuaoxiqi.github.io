(() => {
    const cores = document.getElementById('compute-cores');
    cores.textContent = Number(cores.textContent).toLocaleString('en-US');

    // Mounts may be repeated on one host. Count each locally attached device once.
    const devices = new Set();
    let total = 0;
    let used = 0;
    for (const row of document.querySelectorAll('#facilities tr[data-device]')) {
        const { device, size, used: percent } = row.dataset;
        if (devices.has(device)) continue;
        devices.add(device);
        total += Number(size);
        used += Number(size) * Number(percent) / 100;
    }
    if (!total) return;
    document.getElementById('total-size-display').textContent = total.toFixed(1);
    document.getElementById('storage-used').textContent = used.toFixed(1) + ' TB used';
    document.getElementById('storage-free').textContent = (total - used).toFixed(1) + ' TB available';
    document.querySelector('.usage .meter i').style.width = (100 * used / total) + '%';
    document.getElementById('capacity').hidden = false;
    document.querySelector('.usage').hidden = false;
})();
