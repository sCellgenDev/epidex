# ----------------------------------------------------------- navigation ----

#' Repair the floating table of contents.
#'
#' `toc_float` is drawn by tocify, whose scroll handling has two faults that
#' only show up in a document this long:
#'
#' * `extendPage`. The first time you reach the bottom of the page it appends a
#'   spacer and then scrolls the window to whatever entry it believes is
#'   current -- which, because of the second fault, is a heading near the top.
#'   That is the "the page jumps back to the top, but only once" behaviour.
#' * the active-entry search. It walks the headings measuring the distance to
#'   each and stops at the first one that is further away than the last,
#'   assuming distance falls and then rises. Inside a tabset every hidden tab's
#'   heading sits at the same offset, so the walk stops there and the
#'   highlight never moves past the first tabset in the document.
#'
#' Both are replaced here: no page extension, and an active entry found by
#' taking the last *visible* heading above the top of the viewport, recomputed
#' on scroll and whenever a tab is switched. Everything else about the TOC --
#' its markup, its click handling, its collapsing -- is tocify's still.
#'
#' Written as a script rather than fixed in the Rmd because the fault is in
#' rmarkdown's own asset, which is read-only and shipped with the package.
NAV_SCRIPT <- r"---(
<script>
(function () {
  if (typeof jQuery === "undefined") return;
  var $ = jQuery;
  function init() {
    var box = $("#TOC");
    var toc = box.data("toc-tocify");
    if (!toc) return;
    // tocify's own scroll work, dropped wholesale
    $(window).off("scroll.tocify");
    $(".tocify-extend-page").remove();
    toc.options.extendPage = false;
    toc.extendPageScroll = false;
    var context = $(toc.options.context);
    var current = null;
    // A click on a TOC entry opens that branch and then animates the page
    // there. Scroll events arrive all the way through that animation, and
    // acting on them would re-open whichever branch happens to be under the
    // viewport mid-flight -- which, because tocify's show() hides every other
    // branch, closed the one just clicked and made it take two clicks.
    var holdUntil = 0;
    function activeAnchor() {
      var line = $(window).scrollTop() + 80, best = null;
      context.find("div[data-unique]").each(function () {
        // a heading in an unselected tab is not on the page at all; its
        // offset is its tabset's, which is what misleads tocify
        if (this.offsetParent === null) return true;
        // the anchor is an empty div before its heading; measuring the
        // heading is what tocify itself did, and is what a reader sees
        var el = $(this).next().length ? $(this).next() : $(this);
        if (best === null) best = this;
        if (el.offset().top <= line) { best = this; return true; }
        return false;
      });
      return best;
    }
    function keepInView(item) {
      var el = box[0];
      if (!el || el.scrollHeight <= el.clientHeight + 1) return;
      var a = item[0].getBoundingClientRect(), b = el.getBoundingClientRect();
      if (a.top < b.top) el.scrollTop -= (b.top - a.top) + 16;
      else if (a.bottom > b.bottom) el.scrollTop += (a.bottom - b.bottom) + 16;
    }
    function update() {
      if (Date.now() < holdUntil) return;
      var anchor = activeAnchor();
      var unique = anchor ? $(anchor).attr("data-unique") : null;
      if (unique === current) return;
      current = unique;
      var item = unique ? toc.element.find('li[data-unique="' + unique + '"]') : $();
      toc.element.find("." + toc.focusClass).removeClass(toc.focusClass);
      if (!item.length) return;
      item.addClass(toc.focusClass);
      if (toc.options.showAndHide) toc._triggerShow(item, false);
      keepInView(item);
    }
    var pending = false;
    $(window).off("scroll.mabid").on("scroll.mabid", function () {
      if (pending) return;
      pending = true;
      window.requestAnimationFrame(function () { pending = false; update(); });
    });
    toc.element.off("click.mabid").on("click.mabid", "li", function () {
      // Registered after tocify's own click handler, so it runs once that has
      // opened the branch: hold the scroll handler off until the animation is
      // over, and keep the clicked entry as the active one.
      var unique = $(this).attr("data-unique");
      holdUntil = Date.now() + 900;
      current = unique;
      var item = toc.element.find('li[data-unique="' + unique + '"]');
      toc.element.find("." + toc.focusClass).removeClass(toc.focusClass);
      item.addClass(toc.focusClass);
      if (toc.options.showAndHide) toc._triggerShow(item, false);
    });
    $(document).off("shown.bs.tab.mabid")
      .on("shown.bs.tab.mabid", 'a[data-toggle="tab"]', function () {
        current = null;
        update();
      });
    update();
  }
  // This block sits in the body, so it runs before rmarkdown builds the TOC:
  // both entry points are deferred past every $(document).ready handler.
  $(document).ready(function () { setTimeout(init, 0); });
  $(window).on("load", function () { setTimeout(init, 0); });
})();
</script>
)---"

#' Emit the navigation fix. Called from a `results='asis'` chunk at the end of
#' the report.
report_nav_script <- function() cat(NAV_SCRIPT)
