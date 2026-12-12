(function () {
  var progress = document.querySelector('[data-reading-progress]');
  if (progress) {
    var updateProgress = function () {
      var doc = document.documentElement;
      var available = doc.scrollHeight - doc.clientHeight;
      var value = available > 0 ? (doc.scrollTop / available) * 100 : 0;
      progress.style.setProperty('--reading-progress', value + '%');
    };
    updateProgress();
    document.addEventListener('scroll', updateProgress, { passive: true });
  }

  var themeButton = document.querySelector('[data-theme-toggle]');
  if (themeButton) {
    var themeTransitionTimer;
    var themeColor = document.querySelector('meta[name="theme-color"]');
    var syncTheme = function () {
      var dark = document.documentElement.dataset.theme === 'dark';
      themeButton.setAttribute('aria-pressed', String(dark));
      themeButton.setAttribute('aria-label', dark ? 'Use light theme' : 'Use dark theme');
      if (!themeColor) return;
      var background = window.getComputedStyle(document.documentElement).getPropertyValue('--bg').trim();
      if (background) themeColor.setAttribute('content', background);
    };
    syncTheme();
    themeButton.addEventListener('click', function () {
      var next = document.documentElement.dataset.theme === 'dark' ? 'light' : 'dark';
      window.clearTimeout(themeTransitionTimer);
      if (!window.matchMedia('(prefers-reduced-motion: reduce)').matches) {
        document.documentElement.classList.add('theme-changing');
        themeTransitionTimer = window.setTimeout(function () {
          document.documentElement.classList.remove('theme-changing');
        }, 450);
      }
      document.documentElement.dataset.theme = next;
      try { localStorage.setItem('daniel-theme', next); } catch (error) {}
      syncTheme();
    });
  }

})();
