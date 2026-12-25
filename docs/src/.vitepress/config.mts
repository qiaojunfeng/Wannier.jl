import './prepare.mjs'
import { defineConfig } from 'vitepress'
import { tabsMarkdownPlugin } from 'vitepress-plugin-tabs'
import { mathjaxPlugin } from './mathjax-plugin'
import { juliaReplTransformer } from './julia-repl-transformer'
import footnote from 'markdown-it-footnote'
import path from 'node:path'

const mathjax = mathjaxPlugin()

const navigation = { sidebar: 'REPLACE_ME_DOCUMENTER_VITEPRESS' }
for (const section of navigation.sidebar) {
  for (const group of section.items ?? []) {
    if (group.items) group.collapsed = true
  }
}

const { base } = { base: 'REPLACE_ME_DOCUMENTER_VITEPRESS' }
const versioned = base !== '/'

export default defineConfig({
  base,
  head: versioned ? [
    // REPLACE_ME_DOCUMENTER_VITEPRESS_NOINDEX
    ['script', { src: 'REPLACE_ME_DOCUMENTER_VITEPRESS_VERSIONS_JS' }],
    ['script', { src: base + 'siteinfo.js' }]
  ] : [],
  title: 'REPLACE_ME_DOCUMENTER_VITEPRESS',
  description: 'Wannier functions and electronic structure interpolation in Julia',
  outDir: 'REPLACE_ME_DOCUMENTER_VITEPRESS',
  cleanUrls: true,
  markdown: {
    codeTransformers: [juliaReplTransformer()],
    config(md) {
      md.use(tabsMarkdownPlugin)
      md.use(footnote)
      mathjax.markdownConfig(md)
    }
  },
  vite: {
    plugins: [mathjax.vitePlugin],
    define: {
      __DEPLOY_ABSPATH__: JSON.stringify('REPLACE_ME_DOCUMENTER_VITEPRESS_DEPLOY_ABSPATH')
    },
    resolve: { alias: { '@': path.resolve(__dirname, '../components') } },
    ssr: { noExternal: ['@nolebase/vitepress-plugin-enhanced-readabilities', '@nolebase/ui'] }
  },
  themeConfig: {
    outline: [2, 3],
    search: { provider: 'local' },
    nav: [
      { text: 'Guide', link: '/start' },
      { text: 'Examples', link: '/examples/' },
      { text: 'Theory', link: '/theory/normalization' },
      { text: 'API', link: '/api/model' },
      ...(versioned ? [{ component: 'VersionPicker' }] : [])
    ],
    sidebar: navigation.sidebar,
    socialLinks: [{ icon: 'github', link: 'REPLACE_ME_DOCUMENTER_VITEPRESS' }]
  }
})
