/*
SPDX-FileCopyrightText: PyPSA-SPICE Developers
SPDX-License-Identifier: GPL-2.0-or-later

Adds the Gurubase "Ask AI" widget to the documentation site.
Widget options: https://docs.gurubase.io/integrations/bots/website-widget
*/
(function () {
  function syncTheme() {
    // Material sets data-md-color-scheme on <body>: "default" (light) or "slate" (dark).
    if (!window.chatWidget || !window.chatWidget.switchTheme) return;
    var scheme = document.body.getAttribute("data-md-color-scheme");
    window.chatWidget.switchTheme(scheme !== "slate");
  }

  function initWidget() {
    if (document.getElementById("guru-widget-id")) return;

    var script = document.createElement("script");
    script.src = "https://widget.gurubase.io/widget.latest.min.js";
    script.id = "guru-widget-id";
    script.defer = true;
    script.setAttribute("data-widget-id", "QqK_fKDA5E8VH7DhK12tQkYnd9xLt-jqKRV-BDwhbhY");
    script.setAttribute("data-text", "Ask AI");
    script.setAttribute("data-bg-color", "#448aff");
    script.setAttribute("data-light-mode", "auto");
    script.setAttribute("data-overlap-content", "true");
    script.setAttribute("data-margins", '{"bottom": "20px", "right": "20px"}');

    script.onload = function () {
      var waited = 0;
      var timer = setInterval(function () {
        waited += 250;
        if (window.chatWidget && window.chatWidget.switchTheme) {
          clearInterval(timer);
          syncTheme();
          new MutationObserver(syncTheme).observe(document.body, {
            attributes: true,
            attributeFilter: ["data-md-color-scheme"],
          });
        } else if (waited >= 20000) {
          clearInterval(timer);
        }
      }, 250);
    };

    document.body.appendChild(script);
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", initWidget);
  } else {
    initWidget();
  }
})();
