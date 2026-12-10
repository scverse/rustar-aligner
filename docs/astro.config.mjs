// @ts-check
import { defineConfig } from 'astro/config';
import starlight from '@astrojs/starlight';
import codeblocks, { linksValidatorExclude } from 'starlight-codeblocks';
import starlightLinksValidator from 'starlight-links-validator';
import starlightLlmsTxt from 'starlight-llms-txt';
import starlightPageActions from 'starlight-page-actions';

export default defineConfig({
  site: 'https://scverse.org',
  base: '/rustar-aligner',
  integrations: [
    starlight({
      title: 'rustar-aligner',
      logo: {
        src: './src/assets/rustar-icon.svg',
      },
      favicon: '/favicon.svg',
      components: {
        Footer: './src/components/Footer.astro',
        Head: './src/components/Head.astro',
        Header: './src/components/Header.astro',
      },
      plugins: [
        codeblocks(),
        starlightLlmsTxt({
          projectName: 'rustar-aligner',
          description:
            'rustar-aligner is a Rust reimplementation of the STAR RNA-seq aligner. It takes the same --camelCase command-line parameters as STAR, uses the same defaults and writes the same SAM/BAM, splice junction, gene count and log output files.',
          promote: ['index*', 'getting-started/**'],
          demote: ['about/**'],
        }),
        // No baseUrl, so that starlight-llms-txt alone writes llms.txt.
        starlightPageActions({
          prompt: 'Read {url}, a page from the rustar-aligner docs (a Rust reimplementation of the STAR RNA-seq aligner), so that I can ask questions about it.',
          actions: { chatgpt: true, claude: true, markdown: true },
        }),
        starlightLinksValidator({ exclude: linksValidatorExclude }),
      ],
      customCss: [
        '@fontsource/archivo-narrow/400.css',
        '@fontsource/archivo-narrow/500.css',
        '@fontsource/archivo-narrow/600.css',
        '@fontsource/archivo-narrow/700.css',
        '@fontsource/inter/400.css',
        '@fontsource/inter/500.css',
        '@fontsource/inter/600.css',
        '@fontsource/jetbrains-mono/400.css',
        '@fontsource/jetbrains-mono/500.css',
        '@fontsource/jetbrains-mono/700.css',
        './src/styles/custom.css',
      ],
      social: [
        {
          icon: 'github',
          label: 'GitHub',
          href: 'https://github.com/scverse/rustar-aligner',
        },
      ],
      editLink: {
        baseUrl: 'https://github.com/scverse/rustar-aligner/edit/main/docs/',
      },
      sidebar: [
        {
          label: 'Getting started',
          items: [
            { label: 'Introduction', slug: 'getting-started/introduction' },
            { label: 'Installation', slug: 'getting-started/installation' },
            { label: 'Quick start', slug: 'getting-started/quick-start' },
          ],
        },
        {
          label: 'Guides',
          items: [
            { label: 'Generating a genome index', slug: 'guides/genome-index' },
            { label: 'Single-end alignment', slug: 'guides/single-end' },
            { label: 'Paired-end alignment', slug: 'guides/paired-end' },
            { label: 'Two-pass mode', slug: 'guides/two-pass' },
            { label: 'Streaming input', slug: 'guides/streaming-input' },
            { label: 'Chimeric detection', slug: 'guides/chimeric' },
            { label: 'Gene quantification', slug: 'guides/quantification' },
            { label: 'Bulk total RNA-seq', slug: 'guides/bulk-total-rna' },
            { label: 'Degradation normalization (DegNorm)', slug: 'guides/degnorm' },
            { label: 'Migrating from STAR', slug: 'guides/migrating-from-star' },
          ],
        },
        {
          label: 'Reference',
          items: [
            { label: 'CLI parameters', slug: 'reference/cli-parameters' },
            { label: 'Output files', slug: 'reference/output-files' },
            { label: 'STAR compatibility', slug: 'reference/star-compatibility' },
            { label: 'Performance', slug: 'reference/performance' },
          ],
        },
        {
          label: 'About',
          items: [
            { label: 'Contributing', slug: 'about/contributing' },
            { label: 'Changelog', slug: 'about/changelog' },
            { label: 'License', slug: 'about/license' },
          ],
        },
      ],
    }),
  ],
});
