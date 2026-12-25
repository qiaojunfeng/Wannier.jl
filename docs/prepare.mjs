// Prepare the local VitePress preview after Documenter writes its Markdown.
import { copyFileSync, mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs'
import { join } from 'node:path'

const root = 'build/.documenter'
for (const folder of ['examples', 'theory']) {
  const dest = join(root, 'public', folder)
  mkdirSync(dest, { recursive: true })
  for (const file of readdirSync(join(root, folder))) {
    if (/\.(jl|ipynb|html)$/.test(file)) {
      copyFileSync(join(root, folder, file), join(dest, file))
    }
  }
}

function update(file, transform) {
  const path = join(root, file)
  const source = readFileSync(path, 'utf8')
  const result = transform(source)
  if (result !== source) writeFileSync(path, result)
}

// Link to the static Pluto export without passing it through the Vue router.
update('theory/initial_projection.md', text => text.replace(
  '[click here to download](theory/pluto_fourier.html)',
  '<a href="/theory/pluto_fourier.html" download>Download the notebook</a>'
))

// A few docstrings retain literal @ref links. Use the rendered API anchors
// for these, leaving the undocumented internal helper as inline code.
const bindings = new Map()
const pages = readdirSync(join(root, 'api')).filter(file => file.endsWith('.md'))
for (const page of pages) {
  const text = readFileSync(join(root, 'api', page), 'utf8')
  for (const [, id, name] of text.matchAll(/<a id='(Wannier\.([\w!]+)(?:-[^']+)?)'/g)) {
    if (!bindings.has(name) || id === 'Wannier.' + name) {
      bindings.set(name, '/api/' + page.slice(0, -3) + '#' + encodeURIComponent(id))
    }
  }
}
for (const page of pages) {
  update('api/' + page, text => text.replace(/\[(`([\w!]+)`)\]\(@ref\)/g, (link, code, name) => {
    if (name === '_kpoint_key') return code
    return bindings.has(name) ? '[' + code + '](' + bindings.get(name) + ')' : link
  }))
}
