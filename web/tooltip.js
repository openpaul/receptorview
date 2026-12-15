// Hover and tap tooltips for every element with a `title` (or an SVG `<title>` child).
// The browser's own title tooltip does not show in every browser, never on touch screens,
// and only after a delay; this draws one itself. The first time the pointer reaches an
// element, its title moves to `data-tip` so the native tooltip does not show as well.

const DELAY = 250; // ms before a hover tooltip appears

let box = null;
let current = null;
let timer = 0;

function tipBox() {
  if (!box) {
    box = document.createElement("div");
    box.className = "tip";
    box.id = "tip";
    box.setAttribute("role", "tooltip");
    box.hidden = true;
    document.body.append(box);
  }
  return box;
}

/** The nearest element at or above `el` that has tooltip text, after moving any title into data-tip. */
function owner(el) {
  for (; el && el !== document.body; el = el.parentElement) {
    if (el.tagName === "OPTION" || el.tagName === "SELECT") return null; // native popups: leave alone
    if (el.hasAttribute("title")) {
      const t = el.getAttribute("title");
      el.removeAttribute("title");
      if (t) {
        el.dataset.tip = t;
        if (!el.hasAttribute("aria-label") && !el.textContent.trim()) el.setAttribute("aria-label", t);
      }
    } else if (el instanceof SVGElement) {
      const t = el.querySelector(":scope > title");
      if (t) {
        el.dataset.tip = t.textContent;
        t.remove();
      }
    }
    if (el.dataset?.tip) return el;
  }
  return null;
}

function show(el) {
  clearTimeout(timer);
  const b = tipBox();
  current = el;
  b.textContent = el.dataset.tip;
  b.hidden = false;
  el.setAttribute("aria-describedby", "tip");
  // place below the element, or above when there is no room; keep it inside the window
  const r = el.getBoundingClientRect();
  const w = b.offsetWidth;
  const h = b.offsetHeight;
  const gap = 6;
  let top = r.bottom + gap;
  if (top + h > innerHeight - 4 && r.top - gap - h > 4) top = r.top - gap - h;
  const left = Math.min(Math.max(4, r.left + r.width / 2 - w / 2), innerWidth - w - 4);
  b.style.left = `${left}px`;
  b.style.top = `${Math.max(4, top)}px`;
}

function hide() {
  clearTimeout(timer);
  if (current) current.removeAttribute("aria-describedby");
  current = null;
  if (box) box.hidden = true;
}

document.addEventListener("pointerover", (e) => {
  if (e.pointerType === "touch") return;
  const el = owner(e.target);
  if (el === current) return;
  hide();
  if (el) timer = setTimeout(() => show(el), DELAY);
});

document.addEventListener("pointerout", (e) => {
  if (e.pointerType === "touch") return;
  const el = e.target.closest?.("[data-tip]");
  if (el && e.relatedTarget && el.contains(e.relatedTarget)) return; // moving within the same element
  hide();
});

// touch: a tap shows the tooltip (the tap still does whatever else it does); the next tap
// elsewhere, or scrolling, hides it
document.addEventListener("pointerdown", (e) => {
  if (e.pointerType !== "touch") return;
  const el = owner(e.target);
  if (el && el !== current) show(el);
  else hide();
});

document.addEventListener("focusin", (e) => {
  const el = e.target.matches?.(":focus-visible") ? owner(e.target) : null;
  if (el) show(el);
});
document.addEventListener("focusout", hide);
document.addEventListener("keydown", (e) => e.key === "Escape" && hide());
addEventListener("scroll", hide, { capture: true, passive: true });
