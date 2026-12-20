// AUTOMATIC STATS CALCULATION
document.addEventListener("DOMContentLoaded", function() {
    const publishedPapers = Array.from(document.querySelectorAll('ol.pub-list > .pub-item'));
    document.querySelector('[data-count="published"]').textContent = publishedPapers.length;
    document.querySelector('ol.pub-list').style.setProperty('--paper-start', publishedPapers.length + 1);
    document.querySelector('[data-count="submitted"]').textContent = document.querySelectorAll('ul.pub-list > .pub-item').length;
    document.getElementById('paper-summary').hidden = false;

    const paperData = publishedPapers.map(paper => {
        const authorsElement = paper.querySelector('.pub-authors');
        const venueElement = paper.querySelector('.pub-venue');
        if (!authorsElement || !venueElement) return null;

        const authorsHTML = authorsElement.innerHTML.trim();
        const compactAuthorsHTML = authorsHTML.replace(/\s+/g, '');
        const authorsText = authorsElement.innerText.trim().replace(/\s+/g, ' ');
        const venueText = venueElement.innerText;
        // Group by the journal's bibliographic year rather than the online date.
        const yearMatch = venueText.match(/\b((?:19|20)\d{2})\b/);

        const isFirst = authorsText.startsWith('A. Xu');
        const isCorresponding = compactAuthorsHTML.includes('A.Xu</b><sup>*</sup>') ||
            compactAuthorsHTML.includes('A.Xu<sup>*</sup>');

        return {
            venueText,
            year: yearMatch ? Number(yearMatch[1]) : null,
            isLead: isFirst || isCorresponding
        };
    }).filter(Boolean);

    const journalPapersCount = document.getElementById('count-journal-papers');
    const leadPapersCount = document.getElementById('count-lead-papers');
    if (journalPapersCount) journalPapersCount.innerText = paperData.length;
    if (leadPapersCount) leadPapersCount.innerText = paperData.filter(paper => paper.isLead).length;

    // Define journals to track (name in venue text -> key in map).
    const journalMap = {
        'International Journal of Heat and Mass Transfer': 'ijhmt',
        'Journal of Fluid Mechanics': 'jfm',
        'Physics of Fluids': 'pof',
        'Physical Review Fluids': 'prf',
        'International Journal of Heat and Fluid Flow': 'ijhff',
        'Acta Mechanica Sinica': 'ams'
    };

    const stats = Object.fromEntries(
        Object.values(journalMap).map(key => [key, {a:0, b:0}])
    );

    paperData.forEach(paper => {
        let currentJournalKey = null;
        for (const [fullName, key] of Object.entries(journalMap)) {
            if (paper.venueText.includes(fullName)) {
                currentJournalKey = key;
                break;
            }
        }

        if (currentJournalKey) {
            if (paper.isLead) {
                stats[currentJournalKey].a++;
            } else {
                stats[currentJournalKey].b++;
            }
        }
    });

    // Update DOM
    for (const [key, val] of Object.entries(stats)) {
        const el = document.getElementById(`count-${key}`);
        if (!el) continue;
        const leadCount = el.querySelector('.stat-count-lead');
        const coauthorCount = el.querySelector('.stat-count-coauthor');
        if (leadCount) leadCount.innerText = val.a;
        if (coauthorCount) coauthorCount.innerText = val.b;
    }

    const yearlyCounts = new Map();
    paperData.forEach(paper => {
        if (!paper.year) return;
        if (!yearlyCounts.has(paper.year)) {
            yearlyCounts.set(paper.year, {lead: 0, coauthor: 0});
        }

        const counts = yearlyCounts.get(paper.year);
        if (paper.isLead) {
            counts.lead++;
        } else {
            counts.coauthor++;
        }
    });

    const recordedYears = Array.from(yearlyCounts.keys()).sort((a, b) => a - b);
    const yearlyData = [];
    if (recordedYears.length) {
        for (let year = recordedYears[0]; year <= recordedYears[recordedYears.length - 1]; year++) {
            const counts = yearlyCounts.get(year) || {lead: 0, coauthor: 0};
            yearlyData.push({year, lead: counts.lead, coauthor: counts.coauthor});
        }
    }

    const chartContainer = document.getElementById('yearly-publication-chart');
    if (!chartContainer) return;

    if (!yearlyData.length) {
        chartContainer.textContent = 'No published-paper data available.';
        return;
    }

    const svgNamespace = 'http://www.w3.org/2000/svg';
    const createSvgElement = (name, attributes = {}, text = null) => {
        const element = document.createElementNS(svgNamespace, name);
        Object.entries(attributes).forEach(([key, value]) => element.setAttribute(key, value));
        if (text !== null) element.textContent = text;
        return element;
    };

    let lastChartWidth = 0;
    const renderYearlyChart = () => {
        const width = Math.max(260, Math.round(chartContainer.clientWidth - 20));
        if (Math.abs(width - lastChartWidth) < 2 && chartContainer.firstChild) return;
        lastChartWidth = width;

        const height = 230;
        const margin = {top: 22, right: 16, bottom: 38, left: 42};
        const plotWidth = width - margin.left - margin.right;
        const plotHeight = height - margin.top - margin.bottom;
        const plotBottom = margin.top + plotHeight;
        const dataMaximum = Math.max(...yearlyData.flatMap(item => [item.lead, item.coauthor]));
        const tickStep = Math.max(1, Math.ceil(dataMaximum / 4));
        const axisMaximum = Math.max(1, Math.ceil(dataMaximum / tickStep) * tickStep);
        const compactYears = width < 520;

        const xPosition = index => yearlyData.length === 1
            ? margin.left + plotWidth / 2
            : margin.left + index * plotWidth / (yearlyData.length - 1);
        const yPosition = value => margin.top + (axisMaximum - value) * plotHeight / axisMaximum;

        chartContainer.replaceChildren();
        const svg = createSvgElement('svg', {
            class: 'publication-year-chart',
            viewBox: `0 0 ${width} ${height}`,
            role: 'img',
            'aria-labelledby': 'publication-chart-title publication-chart-description'
        });

        svg.appendChild(createSvgElement('title', {id: 'publication-chart-title'}, 'Publications by Year'));
        svg.appendChild(createSvgElement(
            'desc',
            {id: 'publication-chart-description'},
            yearlyData.map(item => `${item.year}: ${item.lead} first or corresponding author, ${item.coauthor} co-author`).join('; ')
        ));

        for (let value = 0; value <= axisMaximum; value += tickStep) {
            const y = yPosition(value);
            svg.appendChild(createSvgElement('line', {
                class: 'chart-grid-line',
                x1: margin.left,
                x2: width - margin.right,
                y1: y,
                y2: y
            }));
            svg.appendChild(createSvgElement('text', {
                class: 'chart-axis-label',
                x: margin.left - 8,
                y: y + 4,
                'text-anchor': 'end'
            }, String(value)));
        }

        svg.appendChild(createSvgElement('line', {
            class: 'chart-axis-line',
            x1: margin.left,
            x2: margin.left,
            y1: margin.top,
            y2: plotBottom
        }));
        svg.appendChild(createSvgElement('line', {
            class: 'chart-axis-line',
            x1: margin.left,
            x2: width - margin.right,
            y1: plotBottom,
            y2: plotBottom
        }));
        svg.appendChild(createSvgElement('text', {
            class: 'chart-axis-label',
            x: -height / 2,
            y: 12,
            transform: 'rotate(-90)',
            'text-anchor': 'middle'
        }, 'Papers'));

        yearlyData.forEach((item, index) => {
            svg.appendChild(createSvgElement('text', {
                class: 'chart-axis-label',
                x: xPosition(index),
                y: plotBottom + 25,
                'text-anchor': 'middle'
            }, compactYears ? `'${String(item.year).slice(-2)}` : String(item.year)));
        });

        const series = [
            {
                key: 'coauthor',
                label: 'Co-author',
                lineClass: 'chart-line chart-line-coauthor',
                markerClass: 'chart-marker-coauthor',
                marker: 'square'
            },
            {
                key: 'lead',
                label: 'First or Corresponding Author',
                lineClass: 'chart-line chart-line-lead',
                markerClass: 'chart-marker-lead',
                marker: 'circle'
            }
        ];

        series.forEach(seriesItem => {
            const points = yearlyData.map((item, index) => ({
                x: xPosition(index),
                y: yPosition(item[seriesItem.key]),
                value: item[seriesItem.key],
                year: item.year,
                sameValue: item.lead === item.coauthor
            }));

            const pathData = points.map((point, index) =>
                `${index === 0 ? 'M' : 'L'} ${point.x} ${point.y}`
            ).join(' ');
            svg.appendChild(createSvgElement('path', {
                class: seriesItem.lineClass,
                d: pathData
            }));

            points.forEach(point => {
                const commonAttributes = {
                    class: seriesItem.markerClass,
                    tabindex: '0',
                    role: 'img',
                    'aria-label': `${point.year}, ${seriesItem.label}: ${point.value}`
                };
                const marker = seriesItem.marker === 'circle'
                    ? createSvgElement('circle', {...commonAttributes, cx: point.x, cy: point.y, r: 4})
                    : createSvgElement('rect', {...commonAttributes, x: point.x - 4, y: point.y - 4, width: 8, height: 8});
                marker.appendChild(createSvgElement('title', {}, `${point.year}: ${seriesItem.label} — ${point.value}`));
                svg.appendChild(marker);

                const labelY = seriesItem.key === 'coauthor' && point.sameValue
                    ? Math.min(plotBottom + 16, point.y + 16)
                    : Math.max(12, point.y - 9);
                svg.appendChild(createSvgElement('text', {
                    class: `chart-value-label chart-value-label-${seriesItem.key}`,
                    x: point.x,
                    y: labelY
                }, String(point.value)));
            });
        });

        chartContainer.appendChild(svg);
    };

    renderYearlyChart();
    if ('ResizeObserver' in window) {
        const resizeObserver = new ResizeObserver(() => window.requestAnimationFrame(renderYearlyChart));
        resizeObserver.observe(chartContainer);
    } else {
        window.addEventListener('resize', renderYearlyChart);
    }
});

// Keep the citation visible when enlarging its figure.
for (const button of document.querySelectorAll('.pub-graphic-abstract')) {
    const title = button.closest('.pub-item').querySelector('.pub-title').textContent.trim();
    function label(expanded) {
        button.setAttribute('aria-expanded', String(expanded));
        button.title = (expanded ? 'Reduce' : 'Enlarge') + ' graphical abstract';
        button.setAttribute('aria-label', button.title + ' for ' + title);
    }
    function resize(expanded) {
        label(expanded);
        requestAnimationFrame(() => {
            const rect = button.getBoundingClientRect();
            const top = document.getElementById('navBarTop').getBoundingClientRect().bottom;
            if (rect.top < top || rect.bottom > window.innerHeight - 8) {
                button.scrollIntoView({ block: 'nearest', behavior: 'instant' });
            }
        });
    }
    label(false);
    button.addEventListener('click', () => resize(button.getAttribute('aria-expanded') !== 'true'));
    button.addEventListener('keydown', event => {
        if (event.key === 'Escape' && button.getAttribute('aria-expanded') === 'true') resize(false);
    });
}
