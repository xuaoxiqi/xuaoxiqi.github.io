(() => {
    const page = document.querySelector('#articlePost.page-teaching');
    if (!page) return;

    function labelCount(count, singular, plural = `${singular}s`) {
        return `${count.toLocaleString('en-US')} ${count === 1 ? singular : plural}`;
    }

    function appendCount(heading, text) {
        const count = document.createElement('span');
        count.className = 'teaching-count';
        count.textContent = text;
        heading.append(count);
    }

    page.querySelectorAll('[data-student-list]').forEach(heading => {
        const list = page.querySelector(heading.dataset.studentList);
        if (!list) return;
        const count = list.querySelectorAll('.student-card, .graduate-item').length;
        appendCount(heading, labelCount(count, 'student'));
    });

    const currentStudents = page.querySelectorAll('#phd-students .student-card, #master-students .student-card');
    document.getElementById('current-graduate-students').textContent =
        labelCount(currentStudents.length, 'graduate student');

    function summarizeAwards(group, heading) {
        // Count each certificate or scholarship year, including repeat winners.
        const awards = group.querySelectorAll('.cert-item, .scholarship-recipients time').length;
        appendCount(heading, labelCount(awards, 'award'));
    }

    page.querySelectorAll('.honors-section .award-category').forEach(group => {
        const heading = group.querySelector('.award-title');
        if (heading) summarizeAwards(group, heading);
        group.querySelectorAll('.award-sublist > li').forEach(item => {
            const title = item.querySelector('.scholarship-title');
            if (title) summarizeAwards(item, title);
        });
    });

    // Both summaries use the same per-term records as the course table.
    const totals = { courses: 0, hours: 0, students: 0 };
    const format = value => value.toLocaleString('en-US');
    page.querySelectorAll('#undergraduate-courses-table tbody tr').forEach(row => {
        const records = row.querySelectorAll('.course-record-list li[data-year][data-hours][data-students]');
        if (!records.length) return;

        const terms = new Set();
        let hours = 0;
        let students = 0;
        records.forEach(record => {
            const { term, hours: taught, students: enrolled } = record.dataset;
            const h = Number(taught) || 0;
            const n = Number(enrolled) || 0;
            terms.add(term);
            hours += h;
            students += n;
            record.querySelector('[data-record-term]').textContent = term;
            record.querySelector('[data-record-hours]').textContent = format(h);
            record.querySelector('[data-record-students]').textContent = format(n);
            record.setAttribute('aria-label', `${term}, ${labelCount(h, 'hour')}, ${labelCount(n, 'student')}`);
        });

        row.querySelector('[data-course-stat="all-semesters"]').textContent = format(terms.size);
        row.querySelector('[data-semester-label]').textContent = terms.size === 1 ? 'semester' : 'semesters';
        row.querySelector('[data-course-stat="all-hours"]').textContent = format(hours);
        row.querySelector('[data-course-stat="all-students"]').textContent = format(students);
        totals.courses += 1;
        totals.hours += hours;
        totals.students += students;
    });

    for (const [key, value] of Object.entries(totals)) {
        document.querySelectorAll(`[data-summary-stat="all-${key}"]`).forEach(el => {
            el.textContent = format(value);
        });
    }

    document.getElementById('course-overview').hidden = false;
    document.querySelector('[data-count="supervised-students"]').textContent =
        page.querySelectorAll('.student-card, .graduate-item').length;
})();
