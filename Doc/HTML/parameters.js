// Read the page directly so lookup also works from a local file.
const query = document.querySelector('#query');
const results = document.querySelector('#results');
const count = document.querySelector('#count');
const parameters = [...document.querySelectorAll('.options dt')].map(term => {
  // Several components of a vector can share one description.
  let description = term.nextElementSibling;
  while (description.tagName === 'DT') description = description.nextElementSibling;
  const text = term.textContent + ' ' + description.textContent;
  return { id: term.id, text: text.toLowerCase() };
});

query.oninput = () => {
  results.replaceChildren();
  count.textContent = '';
  const text = query.value.trim().toLowerCase();
  if (!text) return;

  const words = text.split(/\s+/);
  const matches = parameters.filter(entry => words.every(word => entry.text.includes(word)));
  // Look up shared settings under the representative name used in the guide.
  if (!matches.length) {
    const key = text
      .replace(/^(bhbh|bhns)_/, 'nsns_')
      .replace(/^((?:grid_(?:set_)?)?(?:ns|bh))[12](?=_|$)/, '$1')
      .replace(/^(eq_(?:update_weight_)?phi)[12]$/, '$1');
    matches.push(...parameters.filter(entry => entry.id.toLowerCase() === key));
  }

  if (!matches.length) {
    count.textContent = 'No matches. Try a shorter name or a word such as spin.';
    return;
  }
  count.textContent = matches.length === 1 ? '1 matching parameter' : matches.length + ' matching parameters';
  for (const entry of matches) {
    const link = document.createElement('a');
    link.href = '#' + entry.id;
    link.textContent = entry.id;
    results.append(link);
  }
};

document.querySelector('#lookup').hidden = false;
