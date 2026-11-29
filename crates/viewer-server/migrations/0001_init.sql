-- Accounts, sessions, and the per-user metadata the viewer needs to be shared.
--
-- Scope note: this database holds identity and things that need names, owners
-- and listing. It deliberately does NOT hold user *files* — job outputs are
-- multi-GB HDF5/CSV and stay on the filesystem under `<work_dir>/users/<id>/`,
-- which is the `srtc-work` volume. See docs/AUTH_AND_USERS.md.

CREATE TABLE users (
    id                  uuid        PRIMARY KEY,
    -- Stored as entered so the UI can show it back the way the user typed it;
    -- uniqueness and lookup are both case-insensitive via users_email_key below.
    email               text        NOT NULL,
    -- Argon2id PHC string. Never a raw or reversibly-encoded password.
    password_hash       text        NOT NULL,
    display_name        text,
    is_admin            boolean     NOT NULL DEFAULT false,
    created_at          timestamptz NOT NULL DEFAULT now(),
    updated_at          timestamptz NOT NULL DEFAULT now(),
    -- Set to disable an account without deleting it (and without orphaning the
    -- user's home directory, projects, or run history).
    disabled_at         timestamptz,
    password_changed_at timestamptz NOT NULL DEFAULT now(),
    -- Login throttling. Cleared on any successful login.
    failed_attempts     integer     NOT NULL DEFAULT 0,
    locked_until        timestamptz
);

-- Functional index rather than the citext extension: same guarantee, no
-- dependency on postgres-contrib being present in whatever image we deploy on.
CREATE UNIQUE INDEX users_email_key ON users (lower(email));

CREATE TABLE sessions (
    -- SHA-256 of the cookie value, never the value itself: a dump of this table
    -- must not let the reader impersonate anyone.
    token_hash   bytea       PRIMARY KEY,
    user_id      uuid        NOT NULL REFERENCES users(id) ON DELETE CASCADE,
    created_at   timestamptz NOT NULL DEFAULT now(),
    -- Slid forward on activity, but never past created_at + the absolute cap.
    expires_at   timestamptz NOT NULL,
    last_seen_at timestamptz NOT NULL DEFAULT now(),
    user_agent   text,
    ip           text
);

CREATE INDEX sessions_user_id_idx ON sessions (user_id);
-- Supports the expired-session sweep.
CREATE INDEX sessions_expires_at_idx ON sessions (expires_at);

-- The blob the viewer already round-trips through /api/project/save|load: the
-- frontend's `SrtcProject` (geometry tree, detectors, materials, spectra refs).
-- Opaque here, exactly as it is opaque to the current file-based endpoint — the
-- schema is the frontend's business and versioned in the payload itself.
CREATE TABLE projects (
    id           uuid        PRIMARY KEY,
    user_id      uuid        NOT NULL REFERENCES users(id) ON DELETE CASCADE,
    name         text        NOT NULL,
    description  text,
    project_json jsonb       NOT NULL,
    created_at   timestamptz NOT NULL DEFAULT now(),
    updated_at   timestamptz NOT NULL DEFAULT now(),
    UNIQUE (user_id, name)
);

CREATE INDEX projects_user_id_updated_at_idx ON projects (user_id, updated_at DESC);

-- A named environment set — proton, electron and heavy-ion fluences/fluxes —
-- so a run can "load all" in one action instead of re-picking three sources.
-- Each species entry is either inline spectrum metadata or a reference to a file
-- in the user's home directory.
CREATE TABLE mission_profiles (
    id          uuid        PRIMARY KEY,
    user_id     uuid        NOT NULL REFERENCES users(id) ON DELETE CASCADE,
    name        text        NOT NULL,
    description text,
    payload     jsonb       NOT NULL,
    created_at  timestamptz NOT NULL DEFAULT now(),
    updated_at  timestamptz NOT NULL DEFAULT now(),
    UNIQUE (user_id, name)
);

CREATE INDEX mission_profiles_user_id_updated_at_idx
    ON mission_profiles (user_id, updated_at DESC);
