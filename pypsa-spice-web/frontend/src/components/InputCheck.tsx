// SPDX-FileCopyrightText: PyPSA-SPICE Developers
// SPDX-License-Identifier: GPL-2.0-or-later

import editorPanelStyles from "./EditorPanel.module.scss";
import workspaceFeedbackStyles from "./WorkspaceFeedback.module.scss";
import styles from "./InputCheck.module.scss";
import Button from "./Button";
import { useState, type ReactNode } from "react";
import { AlertTriangle, CheckCircle2, ListChecks, PencilLine, XCircle } from "lucide-react";

import { checkScenarioInputs } from "../api";
import type { InputCheckItem, InputCheckProblem, InputCheckResult, InputSelection } from "../types";

// Messages about several files have no file name.
const SEVERAL_FILES = "Several files";

function groupByFile(problems: InputCheckProblem[]): [string, string[]][] {
  const groups = new Map<string, string[]>();
  for (const { file, message } of problems) {
    const key = file || SEVERAL_FILES;
    groups.set(key, [...(groups.get(key) || []), message]);
  }
  return [...groups];
}

function plural(count: number, word: string): string {
  return `${count} ${word}${count === 1 ? "" : "s"}`;
}

/** Runs the input consistency check for the selected scenario and lists problems by file. */
export default function InputCheck({ selection }: { selection: InputSelection }) {
  const [result, setResult] = useState<InputCheckResult | null>(null);
  const [checking, setChecking] = useState(false);
  const [error, setError] = useState("");

  const check = async () => {
    setChecking(true);
    setError("");
    try {
      setResult(await checkScenarioInputs(selection));
    } catch (reason) {
      setResult(null);
      setError(reason instanceof Error ? reason.message : "Could not check the scenario inputs.");
    } finally {
      setChecking(false);
    }
  };

  const errorGroups = groupByFile(result?.errors || []);
  const unfilledGroups = groupByFile(result?.unfilled || []);
  const passed = result && !errorGroups.length && !unfilledGroups.length;
  // Messages about several files aren't counted as a file
  const errorFileCount = errorGroups.filter(([file]) => file !== SEVERAL_FILES).length;

  return (
    <section className={[styles["input-check"], editorPanelStyles["editor-panel"]].join(" ")} aria-live="polite">
      <header className={editorPanelStyles["editor-panel-head"]}>
        <div>
          <h2>Input check</h2>
          <code>
            data/{selection.dataset}/{selection.project}/input/{selection.scenario}
          </code>
        </div>
        <Button type="button" onClick={() => void check()} disabled={checking}>
          <ListChecks aria-hidden="true" />
          {checking ? "Checking…" : result ? "Check again" : "Check inputs"}
        </Button>
      </header>
      <div className={styles["input-check-body"]}>
        {checking ? (
          <div className={styles["input-check-loading"]}>
            <span className={workspaceFeedbackStyles["spinner"]} />
            Checking the input files. This takes a few seconds…
          </div>
        ) : error ? (
          <div className={[workspaceFeedbackStyles["notice"], workspaceFeedbackStyles["error"]].join(" ")}>{error}</div>
        ) : passed ? (
          <>
            <div className={[workspaceFeedbackStyles["notice"], workspaceFeedbackStyles["success"]].join(" ")}>
              <CheckCircle2 aria-hidden="true" />
              All {result.checks.length} checks passed on {plural(result.files_checked, "file")}: the inputs match
              base_config.yaml and are filled in.
            </div>
            <CheckList checks={result.checks} />
          </>
        ) : result ? (
          <>
            <p className={styles["input-check-summary"]}>
              {plural(result.errors.length, "error")} in {plural(errorFileCount, "file")} ·{" "}
              {plural(unfilledGroups.length, "file")} not filled yet
            </p>
            <CheckList checks={result.checks} />
            {errorGroups.length > 0 && (
              <ProblemGroup
                title="Errors"
                icon={<AlertTriangle aria-hidden="true" />}
                tone="error"
                groups={errorGroups}
              />
            )}
            {unfilledGroups.length > 0 && (
              <ProblemGroup
                title="Not filled yet"
                icon={<PencilLine aria-hidden="true" />}
                tone="unfilled"
                groups={unfilledGroups}
              />
            )}
          </>
        ) : (
          <p className={editorPanelStyles["field-help"]}>
            Check that the files of <b>{selection.scenario}</b> and the global inputs match the years, currency and
            regions in <code>base_config.yaml</code>, and that every required cell is filled in.
          </p>
        )}
      </div>
    </section>
  );
}

/** Lists every check with what it covers, and whether it passed or how many problems it found. */
function CheckList({ checks }: { checks: InputCheckItem[] }) {
  return (
    <ul className={styles["check-list"]}>
      {checks.map((check) => {
        const passed = check.problem_count === 0;
        const tone = passed ? "passed" : check.level;
        return (
          <li key={check.title} className={styles[tone]}>
            {passed ? <CheckCircle2 aria-label="Passed" /> : <XCircle aria-label="Failed" />}
            <div>
              <strong>{check.title}</strong>
              {!passed && <span> · {plural(check.problem_count, "problem")}</span>}
              <p>{check.detail}</p>
            </div>
          </li>
        );
      })}
    </ul>
  );
}

function ProblemGroup({
  title,
  icon,
  tone,
  groups,
}: {
  title: string;
  icon: ReactNode;
  tone: "error" | "unfilled";
  groups: [string, string[]][];
}) {
  return (
    <div className={[styles["problem-group"], styles[tone]].join(" ")}>
      <h3>
        {icon}
        {title}
      </h3>
      <ul>
        {groups.map(([file, messages]) => (
          <li key={file}>
            <code>{file}</code>
            <ul>
              {messages.map((message, index) => (
                <li key={index}>{message}</li>
              ))}
            </ul>
          </li>
        ))}
      </ul>
    </div>
  );
}
