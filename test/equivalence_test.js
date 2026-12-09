/*
 * Equivalence test: runs the original and the refactored tracking script against
 * stubbed ImageJ and plugin classes, and compares the resulting table, overlay
 * and intensity values.
 *
 * This checks CONTROL FLOW and BOOKKEEPING only — the stubs return fixed
 * geometry, so it cannot verify the contour fitting itself. For that, see
 * docs/VALIDATION.md, which compares real runs inside Fiji.
 *
 * Run with any standalone JavaScript engine, from the repository root:
 *
 *   jsc test/equivalence_test.js
 *   # macOS: /System/Library/Frameworks/JavaScriptCore.framework/\
 *   #          Versions/A/Helpers/jsc
 */

var NEW = "scripts/SACHET_Endosome_Tracking.js";
var OLD = "original/endosome_tracking_sum_channels_correct_efficient.js";
var failures = 0;

function prep(path, isOriginal) {
    var s = read(path).replace(/^importClass\(.*$/gm, "")
                      .replace("instanceof PointRoi", "instanceof PointRoi || true");
    return isOriginal ? "var DoubleArray;\n" + s : s;
}

function run(path, isOriginal, setup, answers) {
    load("test/harness.js");
    Java = { type: function () {
        return function (n) { var a = new Array(n);
                              for (var i = 0; i < n; i++) a[i] = 0; return a; };
    } };
    DIALOG_ANSWERS = answers;
    setup();
    var status;
    try { eval(prep(path, isOriginal)); status = "ok"; }
    catch (e) { status = "threw: " + e; }
    var rows = polars.table.rows;
    return {
        status:  status,
        rows:    rows.length,
        frames:  rows.map(function (r) { return r["frame"]; }).join(","),
        red:     rows.map(function (r) { var v = r["AVG Intensity-Red"];
                                         return v === undefined ? "-" : v; }).join(","),
        green:   rows.map(function (r) { var v = r["AVG Intensity-Green"];
                                         return v === undefined ? "-" : v; }).join(","),
        overlay: overlay.rois.length,
        endT:    endT
    };
}

function compare(label, setup, answers) {
    var a = run(OLD, true,  setup, answers.slice());
    var b = run(NEW, false, setup, answers.slice());
    var same = true, keys = ["status","rows","frames","red","green","overlay","endT"];
    for (var i = 0; i < keys.length; i++) {
        if (String(a[keys[i]]) !== String(b[keys[i]])) {
            same = false;
            print("  MISMATCH " + keys[i] + ": original=" + a[keys[i]]
                                + "  refactored=" + b[keys[i]]);
        }
    }
    print((same ? "PASS  " : "FAIL  ") + label
          + "   [rows=" + a.rows + " frames=" + a.frames + " overlay=" + a.overlay + "]");
    if (!same) failures++;
}

/** Make frame 4 fail on its first attempt only, then succeed. */
function failFrame4Once() {
    var tried = {};
    var Base = PolarLines;
    PolarLines = function () {
        var p = new Base();
        var realProcess = p.process;
        p.process = function (img) {
            if (CURRENT_FRAME === 4 && !tried[4]) { tried[4] = true; FAIL_FRAMES = {4: true}; }
            else FAIL_FRAMES = {};
            return realProcess.call(this, img);
        };
        return p;
    };
}
function noSetup() {}
function failFrame4()  { FAIL_FRAMES = {4: true}; }

print("SACHET original-vs-refactored equivalence");
print("");
compare("A  clean run, no corrections",              noSetup,        [false]);
compare("B  frame 4 fails, operator cancels",        failFrame4,     [false]);
compare("C  frame 4 fails once, operator re-seeds",  failFrame4Once, [true, false]);
compare("D  clean run, then one manual correction",  noSetup,        [true, false]);
print("");
print(failures === 0 ? "All scenarios equivalent."
                     : failures + " scenario(s) diverged.");
