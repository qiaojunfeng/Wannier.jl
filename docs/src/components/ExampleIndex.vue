<script setup lang="ts">
import { useData, withBase } from 'vitepress'
const { theme } = useData()
const groups = theme.value.sidebar.find(section => section.text === 'Examples')
  .items.filter(item => item.items)
</script>

<template>
  <div class="catalog">
    <details v-for="group in groups" :key="group.text">
      <summary>{{ group.text }} <small>{{ group.items.length }}</small></summary>
      <a v-for="page in group.items" :key="page.link" :href="withBase(page.link)">{{ page.text }}</a>
    </details>
  </div>
</template>

<style scoped>
.catalog { margin: 24px 0; border-bottom: 1px solid var(--vp-c-divider) }
details { border-top: 1px solid var(--vp-c-divider); padding: 12px 0 }
summary { font-weight: 600; cursor: pointer }
summary:hover { color: var(--vp-c-brand-1) }
small { float: right; color: var(--vp-c-text-2) }
a { display: block; padding: 5px 18px }
</style>
