"use strict";
(() => {
  // Reading navigation. The desktop contents list and the small-screen
  // chapter selector stay in sync with the article's reading position.
  const $ = id => document.getElementById(id);
  const chapters = [...document.querySelectorAll("article > section[id]")];
  const links = [...document.querySelectorAll(".toc a[href^='#']")];
  const selector = $("chapterSelect"), progress = $("readProgress");
  let scrollQueued = false;
  function syncReadingPosition() {
    scrollQueued = false;
    const height = document.documentElement.scrollHeight - window.innerHeight;
    progress.style.width = Math.max(0, Math.min(100, height > 0 ? 100 * window.scrollY / height : 0)) + "%";
    let current = chapters[0];
    const threshold = Math.min(220, window.innerHeight * .28);
    for (const section of chapters) {
      if (section.getBoundingClientRect().top <= threshold) current = section;
      else break;
    }
    if (!current) return;
    for (const link of links) {
      if (link.getAttribute("href") === "#" + current.id) link.setAttribute("aria-current", "location");
      else link.removeAttribute("aria-current");
    }
    if (document.activeElement !== selector) selector.value = current.id;
  }
  function queueSync() {
    if (!scrollQueued) { scrollQueued = true; requestAnimationFrame(syncReadingPosition); }
  }
  window.addEventListener("scroll", queueSync, { passive:true });
  window.addEventListener("resize", queueSync, { passive:true });
  selector.addEventListener("change", () => {
    const chapter = $(selector.value);
    if (chapter) {
      history.replaceState(null, "", "#" + chapter.id);
      chapter.scrollIntoView({ block:"start" });
      selector.blur();
    }
  });
  queueSync();

  // The original PDF is a normal local asset on GitHub Pages. Its open and
  // download links do not require JavaScript. The optional canvas reader
  // loads PDF.js only on request and falls back to the native PDF viewer.
  const pdfUrl = new URL("direction1.pdf", location.href).href;
  const version = "4.10.38";
  const cdn = "https://cdn.jsdelivr.net/npm/pdfjs-dist@" + version + "/";
  const loadPdfModule = () => import(cdn + "legacy/build/pdf.mjs");
  const read = $("pdfRead"), viewer = $("pdfViewer"), frame = $("pdfFrame");
  const pageBox = $("pdfPage"), canvas = $("pdfCanvas"), status = $("pdfStatus");
  const prev = $("pdfPrev"), next = $("pdfNext"), zoomButton = $("pdfZoom"), counter = $("pdfCounter");
  let pdf = null, pageNo = 1, zoomed = false, busy = false, renderTask = null, renderSequence = 0, lastWidth = 0, resizeTimer;
  function setStatus(text) { status.textContent = text; }
  function setControls() {
    const count = pdf ? pdf.numPages : 7;
    counter.textContent = "עמוד " + pageNo + " מתוך " + count;
    prev.disabled = !pdf || pageNo <= 1;
    next.disabled = !pdf || pageNo >= count;
    zoomButton.disabled = !pdf;
    zoomButton.textContent = zoomed ? "התאמה לרוחב" : "הגדלה";
  }
  async function renderPage(resetScroll = true) {
    if (!pdf || viewer.hidden) return;
    const sequence = ++renderSequence;
    if (renderTask) { try { renderTask.cancel(); await renderTask.promise; } catch (_) {} }
    if (sequence !== renderSequence) return;
    const page = await pdf.getPage(pageNo);
    if (sequence !== renderSequence) return;
    const unit = page.getViewport({ scale: 1 });
    const style = getComputedStyle(pageBox);
    const padding = (parseFloat(style.paddingLeft)||0) + (parseFloat(style.paddingRight)||0);
    const width = Math.max(100, pageBox.clientWidth - padding - 2);
    lastWidth = pageBox.clientWidth;
    const scale = width / unit.width * (zoomed ? 1.65 : 1);
    const viewport = page.getViewport({ scale });
    const ratio = Math.max(1, Math.min(window.devicePixelRatio || 1, 2, Math.sqrt(10000000 / (viewport.width * viewport.height))));
    canvas.width = Math.ceil(viewport.width * ratio);
    canvas.height = Math.ceil(viewport.height * ratio);
    canvas.style.width = viewport.width + "px";
    canvas.style.height = viewport.height + "px";
    canvas.setAttribute("aria-label", "עמוד " + pageNo + " מתוך " + pdf.numPages + " של מסמך המחקר");
    setControls();
    if (resetScroll) { pageBox.scrollTop = 0; pageBox.scrollLeft = 0; }
    const task = page.render({ canvasContext: canvas.getContext("2d"), viewport, transform: ratio === 1 ? null : [ratio,0,0,ratio,0,0] });
    renderTask = task;
    try {
      await task.promise;
      if (sequence === renderSequence) {
        setStatus("המסמך המקורי מוצג כאן. אפשר לעבור בין העמודים, להגדיל או להוריד את הקובץ.");
        renderTask = null;
      }
    } catch (error) {
      if (error && error.name === "RenderingCancelledException") return;
      throw error;
    }
  }
  function fallback() {
    viewer.hidden = true;
    frame.src = pdfUrl + "#view=FitH";
    frame.hidden = false;
    read.disabled = false;
    read.textContent = "פתיחת הקורא המובנה";
    setStatus("הקורא המתקדם אינו זמין בדפדפן. אפשר לקרוא בתצוגה המובנית, או לפתוח את קובץ ה־PDF בכרטיסייה חדשה.");
  }
  read.addEventListener("click", async () => {
    if (busy) return;
    if (!viewer.hidden) { viewer.scrollIntoView({block:"nearest"}); return; }
    if (!frame.hidden) { frame.scrollIntoView({block:"nearest"}); return; }
    busy = true;
    read.disabled = true;
    setStatus("טוען את המסמך המקורי…");
    try {
      const lib = await loadPdfModule();
      lib.GlobalWorkerOptions.workerSrc = cdn + "legacy/build/pdf.worker.mjs";
      pdf = await lib.getDocument({url:pdfUrl, cMapUrl:cdn+"cmaps/", cMapPacked:true, standardFontDataUrl:cdn+"standard_fonts/"}).promise;
      pageNo = 1;
      viewer.hidden = false;
      frame.hidden = true;
      setControls();
      await renderPage();
      read.textContent = "חזרה לקורא";
      viewer.scrollIntoView({block:"nearest"});
    } catch (error) {
      console.warn("PDF canvas viewer unavailable:", error);
      fallback();
    } finally { busy = false; read.disabled = false; }
  });
  function changePage(delta) {
    if (!pdf) return;
    const requested = pageNo + delta;
    if (requested < 1 || requested > pdf.numPages) return;
    pageNo = requested;
    setControls();
    renderPage().catch(fallback);
  }
  prev.addEventListener("click", () => changePage(-1));
  next.addEventListener("click", () => changePage(1));
  zoomButton.addEventListener("click", () => {
    zoomed = !zoomed;
    setControls();
    renderPage().catch(fallback);
  });
  if (typeof ResizeObserver !== "undefined") {
    new ResizeObserver(() => {
      if (!pdf || viewer.hidden || !pageBox.clientWidth || Math.abs(pageBox.clientWidth - lastWidth) < 3) return;
      clearTimeout(resizeTimer);
      resizeTimer = setTimeout(() => renderPage(false).catch(fallback), 150);
    }).observe(pageBox);
  }
  setControls();
})();
