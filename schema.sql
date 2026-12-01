-- Cell count database.
-- Metadata is stored once per project, subject and sample. Counts are stored in
-- long form (one row per sample and population), so a new population is a new
-- row in `populations` and needs no schema change.

PRAGMA foreign_keys = ON;

CREATE TABLE projects (
    project_id TEXT PRIMARY KEY
);

CREATE TABLE subjects (
    subject_id TEXT PRIMARY KEY,
    project_id TEXT NOT NULL REFERENCES projects (project_id),
    condition  TEXT NOT NULL,
    age        INTEGER,
    sex        TEXT CHECK (sex IN ('M', 'F')),
    treatment  TEXT NOT NULL,
    response   TEXT CHECK (response IN ('yes', 'no'))  -- NULL when not reported
);

CREATE TABLE samples (
    sample_id                 TEXT PRIMARY KEY,
    subject_id                TEXT NOT NULL REFERENCES subjects (subject_id),
    sample_type               TEXT NOT NULL,
    time_from_treatment_start INTEGER
);

CREATE TABLE populations (
    name          TEXT PRIMARY KEY,
    display_order INTEGER NOT NULL UNIQUE
);

CREATE TABLE cell_counts (
    sample_id  TEXT    NOT NULL REFERENCES samples (sample_id),
    population TEXT    NOT NULL REFERENCES populations (name),
    count      INTEGER NOT NULL CHECK (count >= 0),
    PRIMARY KEY (sample_id, population)
);

CREATE INDEX idx_subjects_filters
    ON subjects (condition, treatment, response, sex);
CREATE INDEX idx_subjects_project
    ON subjects (project_id);
CREATE INDEX idx_samples_filters
    ON samples (subject_id, sample_type, time_from_treatment_start);
