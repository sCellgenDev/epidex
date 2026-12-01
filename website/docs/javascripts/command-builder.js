/*
 * The run-command builder on the Quick start (step 6).
 *
 * The page holds an ordinary code block with the default command, so the
 * page reads the same without JavaScript and Material gives the block its
 * copy button. Every choice is an option of `epidex run` itself, so the
 * command needs nothing set in the workbook beforehand. This script adds the
 * option rows above it, rewrites the code block's text on every choice, and
 * lists what the chosen setup needs below.
 * Options that cannot go together are struck through, not hidden.
 */
(function () {
  "use strict";

  var ROWS = [
    { key: "os", label: "Your OS", options: [
      ["linux", "Linux"], ["macos", "macOS"], ["windows", "Windows"]] },
    { key: "container", label: "Container", options: [
      ["apptainer", "Apptainer"], ["singularity", "Singularity"], ["docker", "Docker"]] },
    { key: "profile", label: "Profile", options: [
      ["slurm", "slurm"], ["local", "local"], ["local-small", "local-small"]] },
    { key: "where", label: "Where Nextflow runs", options: [
      ["screen", "screen"], ["sbatch", "job wrap"], ["foreground", "Foreground"]] },
    { key: "reference", label: "reference_dir", options: [
      ["command", "On the command line"], ["workbook", "In the workbook"]] }
  ];

  var DEFAULTS = { os: "linux", container: "apptainer", profile: "slurm", where: "screen",
                   reference: "command" };

  /* Why an option is unavailable with the other choices, or null. */
  function blocked(state, key, value) {
    if (key === "os" && value === "windows") return "Windows is not supported";
    if (state.os === "macos") {
      if (key === "container" && value !== "docker") return "macOS runs the image with Docker";
      if (key === "profile" && value === "slurm") return "no Slurm on macOS";
      if (key === "where" && value === "sbatch") return "no Slurm on macOS";
    }
    return null;
  }

  /* After a choice, move any choice that became unavailable to a sensible one. */
  var FALLBACK = { container: "docker", profile: "local-small", where: "foreground" };

  function settle(state) {
    ROWS.forEach(function (row) {
      if (blocked(state, row.key, state[row.key])) {
        var fallback = FALLBACK[row.key];
        if (fallback && !blocked(state, row.key, fallback)) {
          state[row.key] = fallback;
        } else {
          state[row.key] = row.options.map(function (o) { return o[0]; })
            .filter(function (v) { return !blocked(state, row.key, v); })[0];
        }
      }
    });
  }

  var WORKBOOK = "<experiment>_config.xlsx";

  /* One option per line, joined by backslash-newlines; inside the --wrap
     quotes the shell removes those as well. No --outdir: the results go to
     results/ beside gDNA/, in the workbook's directory. */
  function command(state) {
    var options = ["--profile " + state.profile, "--container_engine " + state.container];
    if (state.reference === "command") options.push("--reference_dir <reference_dir>");
    var localJob = state.where === "sbatch" && state.profile !== "slurm";
    if (localJob) options.push("--max_cpus 16", "--max_memory '64 GB'");
    var run = ["epidex run " + WORKBOOK].concat(options);

    var lines = ["cd <project_dir>"];
    if (state.where === "sbatch") {
      var job = ["sbatch", "-J <experiment>"]
        .concat(localJob ? ["-c 16", "--mem 64G"] : ["-c 2", "--mem 8G"])
        .concat(["-t 3-00:00:00", "-o epidex_%j.log"]);
      var wrap = run.map(function (part, i) { return i ? "            " + part : '--wrap "' + part; });
      wrap[wrap.length - 1] += '"';
      lines.push(job.concat(wrap).join(" \\\n    "));
    } else {
      if (state.where === "screen") {
        lines.push("screen -S <experiment>     # detach: Ctrl-a d; reattach: screen -r <experiment>");
      }
      lines.push(run.join(" \\\n    "));
    }
    return lines.join("\n");
  }

  function notes(state) {
    var out = ["Results go to <code>&lt;project_dir&gt;/results</code>, beside " +
               "<code>gDNA/</code>, unless the workbook's Pipeline settings sheet names an " +
               "<code>outdir</code>; add <code>--outdir DIR</code> to put them elsewhere."];
    if (state.reference === "workbook") {
      out.push("Needs <code>reference_dir</code> set on the workbook's Site sheet (step 4).");
    }
    if (state.where === "sbatch") {
      out.push("<code>sbatch</code> passes your environment on: activate whatever provides " +
               "<code>epidex</code>, <code>nextflow</code> and the container runtime before " +
               "submitting. Follow it with <code>tail -f epidex_&lt;jobid&gt;.log</code>; " +
               "<code>scancel &lt;jobid&gt;</code> stops it and the jobs it submitted.");
      if (state.profile !== "slurm") {
        out.push("With profile <code>" + state.profile + "</code>, every task runs inside this " +
                 "one job, so it asks for 16 CPUs and 64 GB and caps the tasks to match.");
      }
    }
    if (state.where === "screen" && state.os === "linux") {
      out.push("On a cluster, start the session on a login node that allows long-running " +
               "processes, and reattach from that node. A session inside an interactive job " +
               "ends with the job.");
    }
    if (state.where === "foreground") {
      out.push("Closing the terminal stops the run. Start it again with <code>-- -resume</code> " +
               "added to the <code>epidex run</code> line.");
    }
    if (state.profile === "local-small") {
      out.push("<code>local-small</code> caps every task at 8 CPUs and 14 GB. The minimap2 and " +
               "STAR indexes of a full mammalian genome need about 16 and 32 GB to build, so " +
               "use a small test reference (Installation, step 4) or build the indexes elsewhere.");
    }
    if (state.container === "docker") {
      out.push("Docker pulls <code>ghcr.io/scellgendev/epidex</code> once per machine, " +
               "instead of the <code>.sif</code> download below" +
               (state.os === "macos" ? "; Docker Desktop has to be running." : "."));
    }
    return out;
  }

  function render(root, state) {
    root.querySelectorAll(".cb-option").forEach(function (button) {
      var key = button.getAttribute("data-key");
      var value = button.getAttribute("data-value");
      var why = blocked(state, key, value);
      button.disabled = !!why;
      button.title = why || "";
      button.setAttribute("aria-pressed", String(state[key] === value));
    });
    var code = root.querySelector("pre code");
    if (code) code.textContent = command(state);
    var list = root.querySelector(".cb-notes");
    if (list) {
      list.innerHTML = notes(state).map(function (n) { return "<li>" + n + "</li>"; }).join("");
    }
  }

  function build(root) {
    var state = Object.assign({}, DEFAULTS);
    var rows = document.createElement("div");
    rows.className = "cb-rows";
    ROWS.forEach(function (row) {
      var line = document.createElement("div");
      line.className = "cb-row";
      line.setAttribute("role", "group");
      var label = document.createElement("div");
      label.className = "cb-label";
      label.textContent = row.label;
      line.setAttribute("aria-label", row.label);
      var options = document.createElement("div");
      options.className = "cb-options";
      row.options.forEach(function (option) {
        var button = document.createElement("button");
        button.type = "button";
        button.className = "cb-option";
        button.setAttribute("data-key", row.key);
        button.setAttribute("data-value", option[0]);
        button.textContent = option[1];
        button.addEventListener("click", function () {
          state[row.key] = option[0];
          settle(state);
          render(root, state);
        });
        options.appendChild(button);
      });
      line.appendChild(label);
      line.appendChild(options);
      rows.appendChild(line);
    });
    root.insertBefore(rows, root.firstChild);
    var list = document.createElement("ul");
    list.className = "cb-notes";
    root.appendChild(list);
    settle(state);
    render(root, state);
  }

  function start() {
    document.querySelectorAll(".cmd-builder").forEach(build);
  }

  if (typeof module !== "undefined" && module.exports) {
    module.exports = { command: command, notes: notes, settle: settle, blocked: blocked,
                       DEFAULTS: DEFAULTS, ROWS: ROWS, build: build };
  }
  if (typeof document !== "undefined") {
    if (document.readyState === "loading") {
      document.addEventListener("DOMContentLoaded", start);
    } else {
      start();
    }
  }
})();
