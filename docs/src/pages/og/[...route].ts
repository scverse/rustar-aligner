import { getCollection } from 'astro:content';
import { OGImageRoute } from 'astro-og-canvas';
import sharp from 'sharp';

// CanvasKit can't decode SVG. density keeps the mark sharp after the downscale.
const logo = 'node_modules/.astro/og-logo.png';
await sharp('src/assets/rustar-icon.svg', { density: 144 }).resize({ width: 400 }).png().toFile(logo);

const entries = await getCollection('docs');

export const { getStaticPaths, GET } = await OGImageRoute({
  pages: Object.fromEntries(entries.map((entry) => [entry.id, entry.data])),

  getImageOptions: (_path, page) => ({
    title: page.title,
    description: page.description ?? '',
    logo: { path: logo, size: [140] },
    bgGradient: [
      [0, 17, 33],
      [1, 26, 45],
    ],
    border: { color: [54, 202, 241], width: 16, side: 'inline-start' },
    padding: 60,
    fonts: [
      'https://api.fontsource.org/v1/fonts/archivo-narrow/latin-600-normal.ttf',
      'https://api.fontsource.org/v1/fonts/inter/latin-400-normal.ttf',
    ],
    font: {
      title: { families: ['Archivo Narrow'], weight: 'SemiBold', color: [240, 234, 226], size: 72, lineHeight: 1.15 },
      description: { families: ['Inter'], color: [197, 188, 176], size: 36, lineHeight: 1.4 },
    },
  }),
});
