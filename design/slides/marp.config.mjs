import { Marp } from '@marp-team/marp-core/full';
import { renderMermaidSVG } from 'beautiful-mermaid';

export default {
  engine: (options) => {
    const marp = new Marp(options);
    // Use the full engine's Mermaid parser with a shared offline diagram style.
    marp.markdown.renderer.rules.marp_mermaid = (tokens, index) => {
      const svg = renderMermaidSVG(tokens[index].content, {
        font: 'Arial', padding: 4, nodeSpacing: 18, layerSpacing: 28,
        transparent: true, bg: '#ffffff', fg: '#17283d', line: '#64798d',
        accent: '#007c83', muted: '#516276', surface: '#eef5f8', border: '#c1d1dc',
      }).replace(/@import\s+url\([^)]*\);/g, '');
      return `<p>${svg.replace(/^<svg\b/, '<svg data-marp-mermaid')}</p>\n`;
    };
    return marp;
  },
  themeSet: './theme.css',
  html: true,
  bespoke: { progress: true },
};
