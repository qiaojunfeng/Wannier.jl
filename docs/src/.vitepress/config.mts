import { mkdirSync, writeFileSync } from 'node:fs'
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

export default defineConfig({
  base: 'REPLACE_ME_DOCUMENTER_VITEPRESS',
  title: 'REPLACE_ME_DOCUMENTER_VITEPRESS',
  description: 'Wannier functions and electronic structure interpolation in Julia',
  outDir: 'REPLACE_ME_DOCUMENTER_VITEPRESS',
  cleanUrls: true,
  // Keep bookmarks to Documenter's trailing-slash pages working.
  buildEnd({ pages, outDir }) {
    for (const page of pages) {
      if (path.basename(page) === 'index.md') continue
      const dir = path.join(outDir, page.slice(0, -3))
      mkdirSync(dir, { recursive: true })
      const url = '../' + path.basename(dir) + '.html'
      writeFileSync(path.join(dir, 'index.html'),
        `<!doctype html><script>location.replace('${url}'+location.search+location.hash)</script><a href="${url}">Continue</a>`)
    }
  },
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
      { text: 'Examples', link: '/examples_foreword' },
      { text: 'Theory', link: '/theory/normalization' },
      { text: 'API', link: '/api/model' }
    ],
    sidebar: navigation.sidebar,
    socialLinks: [{ icon: 'github', link: 'REPLACE_ME_DOCUMENTER_VITEPRESS' }]
  }
})
