// With sharp installed, run: node scripts/gallery-thumbnails.js images/gallery/<photo>.jpg
const fs = require('node:fs');
const path = require('node:path');
const sharp = require('sharp');

async function generate(files) {
    if (!files.length) throw new Error('Pass one or more Gallery JPEG paths.');
    for (const file of files) {
        const { dir, name, ext } = path.parse(file);
        if (!/^\.jpe?g$/i.test(ext)) throw new Error(`Expected a JPEG: ${file}`);
        const output = path.join(dir, 'thumbs');
        fs.mkdirSync(output, { recursive: true });
        for (const width of [560, 1120]) {
            await sharp(file).autoOrient().resize({ width }).webp({ quality: 84 })
                .toFile(path.join(output, `${name}-${width}.webp`));
        }
    }
}

generate(process.argv.slice(2)).catch(error => {
    console.error(error.message);
    process.exitCode = 1;
});
