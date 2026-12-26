const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const { parseNews, archiveItems, articleSlug, metaImage, extractMainContent } = require('./archive-news');

function fixtureReport(name, datetime, source) {
  return { title: name, datetime, date: datetime, source, image: './images/news/' + name + '/cover.jpg',
    archive: 'example-org-' + name, url: 'https://example.org/' + name + '.htm' };
}

test('a merged event keeps three independently restorable reports with their own metadata', function () {
  const reports = [fixtureReport('college', '2024-01-03', 'College'),
    fixtureReport('society', '2023-12-25', 'Society'), fixtureReport('university', '2023-12-29', 'University')];
  const news = parseNews(JSON.stringify([{ title: 'One award', summary: 'Award announcement', category: 'Recognition', reports }]));
  const articles = archiveItems(news);
  assert.equal(news.length, 1);
  assert.equal(articles.length, 3);
  for (let i = 0; i < reports.length; i++) {
    for (const field of Object.keys(reports[i])) assert.equal(articles[i][field], reports[i][field]);
    assert.equal(articles[i].storyIndex, 0);
    assert.equal(articles[i].reportIndex, i);
    assert.equal(articleSlug(articles[i].url), reports[i].archive);
  }
  assert.throws(() => parseNews(JSON.stringify([{ ...news[0], reports: [] }])), /no reports/);
  assert.throws(() => parseNews(JSON.stringify([{ ...news[0], reports: [reports[0], reports[0]] }])), /Duplicate/);
  const older = { ...news[0], reports: [fixtureReport('older', '2020-01-01', 'Old source')] };
  assert.throws(() => parseNews(JSON.stringify([older, news[0]])), /earliest report date/);
});

test('all site reports remain mapped to their original archive metadata and available cover', function () {
  const root = path.resolve(__dirname, '..');
  const stories = parseNews(fs.readFileSync(path.join(root, '_data/news.json'), 'utf8'));
  const articles = archiveItems(stories);
  const manifest = JSON.parse(fs.readFileSync(path.join(root, 'news-backups/manifest.json'), 'utf8'));
  const byUrl = new Map(manifest.archives.map(entry => [entry.originalUrl, entry]));
  assert.equal(articles.length, byUrl.size);
  for (const article of articles) {
    const archive = byUrl.get(article.url);
    assert.ok(archive, 'Missing archive for ' + article.url);
    assert.equal(article.archive, archive.slug);
    assert.equal(article.title, archive.title);
    assert.equal(article.source, archive.source);
    assert.equal(article.datetime, archive.publishedAt);
    assert.equal(article.image, archive.cover);
    assert.ok(fs.existsSync(path.join(root, article.image)));
    assert.ok(fs.existsSync(path.join(root, archive.package)));
    if (article.local_copy) {
      const restored = fs.readFileSync(path.join(root, 'news-archive', 'restored', article.archive + '.html'), 'utf8');
      assert.ok(restored.includes(article.url), 'Restored article should retain the original URL');
      for (const [, image] of restored.matchAll(/<img\b[^>]*\bsrc="([^"]+)"/gi)) {
        assert.ok(image.startsWith('./images/news/') && fs.existsSync(path.join(root, image)), image);
      }
    }
  }
});

test('The Paper archives the full article and uses its configured cover instead of its platform icon', function () {
  const content = '<p>Society report</p><img src=\\"https://example.org/body.jpg\\">';
  const data = { props: { pageProps: { detailData: { contentDetail: {
    content, pic: 'https://example.org/article-cover.jpg'
  } } } } };
  const html = '<meta property="og:image" content="https://file.thepaper.cn/clt/img/gov_small.png">' +
    '<div>Platform navigation</div><script id="__NEXT_DATA__" type="application/json">' + JSON.stringify(data) + '</script>';
  assert.equal(metaImage(html), 'https://example.org/article-cover.jpg');
  assert.equal(extractMainContent(html), '<p>Society report</p><img src="https://example.org/body.jpg">');
  assert.equal(metaImage('<meta property="og:image" content="https://file.thepaper.cn/clt/img/gov_small.png">'), '');
});

test('university articles with different numbered body containers exclude surrounding navigation', function () {
  for (const id of ['vsb_content', 'vsb_content_4', 'vsb_content_1109']) {
    assert.equal(extractMainContent('<div>Navigation</div><div id="' + id + '"><p>Report</p><div>Image caption</div></div><div>Footer</div>'),
      '<p>Report</p><div>Image caption</div>');
  }
});

test('existing WeChat metadata cover and article-body extraction remain supported', function () {
  const html = '<meta property="og:image" content="https://example.org/wechat.jpg?a=1&amp;b=2">' +
    '<div id="js_content"><p>WeChat article</p></div>';
  assert.equal(metaImage(html), 'https://example.org/wechat.jpg?a=1&b=2');
  assert.equal(extractMainContent(html), '<p>WeChat article</p>');
});

test('PKU articleDiv extraction excludes its similarly named style element and page navigation', function () {
  const body = '<p>Conference report</p><div><img src="../../images/talk.jpg"><p>Speaker caption</p></div>';
  const html = '<div>Navigation</div><div class="gp-article">' +
    '<style id="articleDivCss">.gpCmsArticle00{}</style>' +
    '<div id="articleDiv" class="gpCmsArticle00">' + body + '</div></div><div>Footer</div>';
  assert.equal(extractMainContent(html), body);
});

test('PKU College of Engineering reports retain images and omit navigation', function () {
  const body = '<p>Forum</p><div><img src="/group.jpg"></div>';
  assert.equal(extractMainContent('<div class="article-page"><div class="article-cont">' +
    body + '</div><div>Footer</div></div>'), body);
});

test('Sina notices keep the list without hidden adverts or the app QR code', function () {
  const notice = '<p>青年拔尖人才</p><p>徐 翱</p>';
  const html = '<div id="artibody"><!--article_adlist[<img src="ad.jpg">]-->' + notice +
    '<div class="clearfix appendQr_wrap"><img src="qr.png"></div></div>';
  assert.equal(extractMainContent(html), notice);
});

test('archived PDF preview and original link identify the same page', function () {
  const report = { ...fixtureReport('society', '2024-01-02', 'Society'),
    url: 'https://example.org/society.pdf#page=67', pdf_page: 67 };
  const story = { title: 'Profile', summary: 'Annual report', category: 'Recognition', reports: [report] };
  assert.equal(parseNews(JSON.stringify([story]))[0].reports[0].pdf_page, 67);
  report.pdf_page = 66;
  assert.throws(() => parseNews(JSON.stringify([story])), /pdf_page/);
});
