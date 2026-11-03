use anyhow::{anyhow, bail, Context, Result};
use clap::ValueEnum;
use reqwest::blocking::Client;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::io::Read as IoRead;
use std::path::PathBuf;

const AUTH_CONFIG_ENV: &str = "SEQCHECK_AUTH_CONFIG";
const REMOTE_USER_AGENT: &str = "seqcheck/0.2";

#[derive(Debug, Clone, Serialize)]
pub struct ConfigLocation {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub path: Option<PathBuf>,
    pub source: String,
    pub exists: bool,
}

#[derive(Debug, Clone, Default, Deserialize, Serialize)]
struct AuthConfigFile {
    #[serde(default)]
    profiles: BTreeMap<String, AuthProfile>,
}

#[derive(Debug, Clone, Deserialize, Serialize, PartialEq, Eq, ValueEnum)]
#[serde(rename_all = "lowercase")]
pub enum AuthKind {
    Basic,
}

#[derive(Debug, Clone, Deserialize, Serialize, PartialEq, Eq)]
pub struct AuthProfile {
    #[serde(default)]
    pub hosts: Vec<String>,
    pub kind: AuthKind,
    pub username_env: String,
    pub password_env: String,
}

#[derive(Debug, Clone)]
pub struct AuthRegistry {
    location: ConfigLocation,
    profiles: BTreeMap<String, AuthProfile>,
}

#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
pub struct ProfileSummary {
    pub name: String,
    pub kind: AuthKind,
    pub hosts: Vec<String>,
    pub username_env: String,
    pub username_present: bool,
    pub password_env: String,
    pub password_present: bool,
}

#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
pub struct ResolvedProfileSummary {
    pub url: String,
    pub host: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub profile: Option<ProfileSummary>,
}

#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
pub struct InitProfileOutput {
    pub profile: String,
    pub path: PathBuf,
    pub created_config: bool,
    pub updated_profile: bool,
    pub hosts: Vec<String>,
    pub kind: AuthKind,
    pub username_env: String,
    pub password_env: String,
}

#[derive(Debug, Clone)]
pub struct RemoteAccess {
    registry: AuthRegistry,
    selected_profile: Option<String>,
}

#[derive(Debug, Clone)]
struct ResolvedCredentials {
    username: String,
    password: String,
}

impl AuthRegistry {
    pub fn load() -> Result<Self> {
        let location = config_location();
        let profiles = load_profiles(&location)?;
        Ok(Self { location, profiles })
    }

    pub fn location(&self) -> &ConfigLocation {
        &self.location
    }

    pub fn profile_summaries(&self) -> Vec<ProfileSummary> {
        self.profiles
            .iter()
            .map(|(name, profile)| ProfileSummary {
                name: name.clone(),
                kind: profile.kind.clone(),
                hosts: profile.hosts.clone(),
                username_env: profile.username_env.clone(),
                username_present: env::var_os(&profile.username_env).is_some(),
                password_env: profile.password_env.clone(),
                password_present: env::var_os(&profile.password_env).is_some(),
            })
            .collect()
    }

    pub fn resolve_summary(
        &self,
        url: &str,
        selected_profile: Option<&str>,
    ) -> Result<ResolvedProfileSummary> {
        let host = host_from_url(url)?;
        let profile = self
            .resolve_profile(&host, selected_profile)?
            .map(|(name, profile)| ProfileSummary {
                name,
                kind: profile.kind.clone(),
                hosts: profile.hosts.clone(),
                username_env: profile.username_env.clone(),
                username_present: env::var_os(&profile.username_env).is_some(),
                password_env: profile.password_env.clone(),
                password_present: env::var_os(&profile.password_env).is_some(),
            });
        Ok(ResolvedProfileSummary {
            url: url.to_string(),
            host,
            profile,
        })
    }

    fn resolve_credentials(
        &self,
        url: &str,
        selected_profile: Option<&str>,
    ) -> Result<Option<ResolvedCredentials>> {
        let host = host_from_url(url)?;
        let Some((profile_name, profile)) = self.resolve_profile(&host, selected_profile)? else {
            return Ok(None);
        };

        let username = match env::var(&profile.username_env) {
            Ok(value) => value,
            Err(err) => {
                if selected_profile.is_none() {
                    return Ok(None);
                }
                return Err(err).with_context(|| {
                    format!(
                        "auth profile '{}' requires env var '{}' for host '{}'",
                        profile_name, profile.username_env, host
                    )
                });
            }
        };
        let password = match env::var(&profile.password_env) {
            Ok(value) => value,
            Err(err) => {
                if selected_profile.is_none() {
                    return Ok(None);
                }
                return Err(err).with_context(|| {
                    format!(
                        "auth profile '{}' requires env var '{}' for host '{}'",
                        profile_name, profile.password_env, host
                    )
                });
            }
        };

        Ok(Some(ResolvedCredentials { username, password }))
    }

    fn resolve_profile(
        &self,
        host: &str,
        selected_profile: Option<&str>,
    ) -> Result<Option<(String, &AuthProfile)>> {
        if let Some(profile_name) = selected_profile {
            let profile = self.profiles.get(profile_name).ok_or_else(|| {
                anyhow!(
                    "auth profile '{}' is not defined in {}",
                    profile_name,
                    display_config_path(&self.location)
                )
            })?;
            if !profile.matches_host(host) {
                bail!(
                    "auth profile '{}' does not match host '{}'",
                    profile_name,
                    host
                );
            }
            return Ok(Some((profile_name.to_string(), profile)));
        }

        let matches: Vec<(String, &AuthProfile)> = self
            .profiles
            .iter()
            .filter(|(_, profile)| profile.matches_host(host))
            .map(|(name, profile)| (name.clone(), profile))
            .collect();

        match matches.len() {
            0 => Ok(None),
            1 => Ok(matches.into_iter().next()),
            _ => {
                let names = matches
                    .into_iter()
                    .map(|(name, _)| name)
                    .collect::<Vec<_>>()
                    .join(", ");
                bail!("multiple auth profiles match host '{}': {}", host, names)
            }
        }
    }
}

impl AuthProfile {
    fn matches_host(&self, host: &str) -> bool {
        self.hosts
            .iter()
            .any(|candidate| canonical_profile_host(candidate).as_deref() == Some(host))
    }
}

fn canonical_profile_host(host: &str) -> Option<String> {
    let host = host.trim_matches(['[', ']']);
    if let Ok(address) = host.parse::<std::net::IpAddr>() {
        return Some(address.to_string());
    }
    if host.is_empty() || host.contains(['/', '\\', '?', '#', '@', ':', '%']) {
        return None;
    }
    host_from_url(&format!("https://{host}/")).ok()
}

impl RemoteAccess {
    pub fn anonymous() -> Self {
        Self {
            registry: AuthRegistry {
                location: ConfigLocation {
                    path: None,
                    source: "anonymous".to_string(),
                    exists: false,
                },
                profiles: BTreeMap::new(),
            },
            selected_profile: None,
        }
    }

    pub fn load(selected_profile: Option<&str>) -> Result<Self> {
        let registry = AuthRegistry::load()?;
        if let Some(profile_name) = selected_profile {
            if !registry.profiles.contains_key(profile_name) {
                bail!(
                    "auth profile '{}' is not defined in {}",
                    profile_name,
                    display_config_path(registry.location())
                );
            }
        }
        Ok(Self {
            registry,
            selected_profile: selected_profile.map(|profile| profile.to_string()),
        })
    }

    pub fn with_reader<T, F>(&self, url: &str, read_fn: F) -> Result<T>
    where
        F: FnOnce(Box<dyn IoRead>) -> Result<T>,
    {
        let url = reqwest::Url::parse(url).context("invalid remote URL")?;
        let credentials = self
            .registry
            .resolve_credentials(url.as_str(), self.selected_profile.as_deref())?;

        let client = Client::builder()
            .user_agent(REMOTE_USER_AGENT)
            .build()
            .with_context(|| format!("failed to build HTTP client for '{}'", url))?;

        let mut request = client.get(url.clone());
        if let Some(credentials) = credentials {
            request = request.basic_auth(credentials.username, Some(credentials.password));
        }

        let response = request
            .send()
            .with_context(|| format!("failed to send HTTP request for '{}'", url))?;

        let status = response.status();
        if !status.is_success() {
            let body = response.text().unwrap_or_default();
            let body = body.trim();
            if body.is_empty() {
                bail!("HTTP {} while reading '{}'", status, url);
            }
            bail!(
                "HTTP {} while reading '{}': {}",
                status,
                url,
                summarize_http_body(body)
            );
        }

        read_fn(Box::new(response)).with_context(|| format!("failed to read '{}'", url))
    }
}

fn summarize_http_body(body: &str) -> String {
    let compact = body.split_whitespace().collect::<Vec<_>>().join(" ");
    let limit = 200;
    if compact.chars().count() <= limit {
        compact
    } else {
        format!("{}...", compact.chars().take(limit).collect::<String>())
    }
}

pub fn init_profile(profile_name: &str, profile: AuthProfile) -> Result<InitProfileOutput> {
    let location = config_location();
    let path = location
        .path
        .clone()
        .ok_or_else(|| anyhow!("no auth config path is available on this system"))?;

    let mut config = if path.exists() {
        read_config_file(&path)?
    } else {
        AuthConfigFile::default()
    };

    let created_config = !path.exists();
    let updated_profile = config.profiles.contains_key(profile_name);
    config
        .profiles
        .insert(profile_name.to_string(), profile.clone());

    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).with_context(|| {
            format!(
                "failed to create auth config directory '{}'",
                parent.display()
            )
        })?;
    }

    let text = toml::to_string_pretty(&config)
        .with_context(|| format!("failed to serialize auth config '{}'", path.display()))?;
    fs::write(&path, text)
        .with_context(|| format!("failed to write auth config '{}'", path.display()))?;

    Ok(InitProfileOutput {
        profile: profile_name.to_string(),
        path,
        created_config,
        updated_profile,
        hosts: profile.hosts,
        kind: profile.kind,
        username_env: profile.username_env,
        password_env: profile.password_env,
    })
}

fn config_location() -> ConfigLocation {
    if let Some(path) = env::var_os(AUTH_CONFIG_ENV).map(PathBuf::from) {
        return ConfigLocation {
            exists: path.exists(),
            path: Some(path),
            source: format!("env:{}", AUTH_CONFIG_ENV),
        };
    }

    if let Some(base) = env::var_os("XDG_CONFIG_HOME").map(PathBuf::from) {
        let path = base.join("seqcheck").join("auth.toml");
        return ConfigLocation {
            exists: path.exists(),
            path: Some(path),
            source: "xdg_config_home".to_string(),
        };
    }

    if let Some(home) = env::var_os("HOME").map(PathBuf::from) {
        let path = home.join(".config").join("seqcheck").join("auth.toml");
        return ConfigLocation {
            exists: path.exists(),
            path: Some(path),
            source: "home_default".to_string(),
        };
    }

    ConfigLocation {
        path: None,
        source: "unavailable".to_string(),
        exists: false,
    }
}

fn load_profiles(location: &ConfigLocation) -> Result<BTreeMap<String, AuthProfile>> {
    let Some(path) = &location.path else {
        return Ok(BTreeMap::new());
    };

    if !path.exists() {
        if location.source.starts_with("env:") {
            bail!("auth config does not exist: {}", path.display());
        }
        return Ok(BTreeMap::new());
    }

    let parsed = read_config_file(path)?;
    Ok(parsed.profiles)
}

fn read_config_file(path: &PathBuf) -> Result<AuthConfigFile> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("failed to read auth config '{}'", path.display()))?;
    toml::from_str(&text)
        .with_context(|| format!("failed to parse auth config '{}'", path.display()))
}

fn host_from_url(url: &str) -> Result<String> {
    let parsed = reqwest::Url::parse(url).context("invalid remote URL")?;
    let host = parsed.host_str().context("remote URL has no host")?;
    Ok(host
        .trim_start_matches('[')
        .trim_end_matches(']')
        .to_string())
}

fn display_config_path(location: &ConfigLocation) -> String {
    location
        .path
        .as_ref()
        .map(|path| path.display().to_string())
        .unwrap_or_else(|| "<unavailable>".to_string())
}

#[cfg(test)]
pub(crate) fn test_env_lock() -> &'static std::sync::Mutex<()> {
    use std::sync::{Mutex, OnceLock};

    static LOCK: OnceLock<Mutex<()>> = OnceLock::new();
    LOCK.get_or_init(|| Mutex::new(()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::net::TcpListener;
    use std::path::Path;
    use std::thread;

    fn write_config(root: &Path, text: &str) -> PathBuf {
        let path = root.join("auth.toml");
        fs::write(&path, text).unwrap();
        path
    }

    #[test]
    fn test_registry_loads_profiles_from_env_path() {
        let _guard = test_env_lock()
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let root = env::temp_dir().join(format!(
            "seqcheck-auth-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(&root).unwrap();
        let path = write_config(
            &root,
            r#"
[profiles.igvf]
hosts = ["api.data.igvf.org", "data.igvf.org"]
kind = "basic"
username_env = "IGVF_ACCESS_KEY_ID"
password_env = "IGVF_ACCESS_KEY_SECRET"
"#,
        );

        env::set_var(AUTH_CONFIG_ENV, &path);
        let registry = AuthRegistry::load().unwrap();
        env::remove_var(AUTH_CONFIG_ENV);

        assert_eq!(registry.profile_summaries().len(), 1);
        assert_eq!(registry.profile_summaries()[0].name, "igvf");

        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn test_resolve_summary_matches_host() {
        let _guard = test_env_lock()
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let root = env::temp_dir().join(format!(
            "seqcheck-auth-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(&root).unwrap();
        let path = write_config(
            &root,
            r#"
[profiles.igvf]
hosts = ["api.data.igvf.org"]
kind = "basic"
username_env = "IGVF_ACCESS_KEY_ID"
password_env = "IGVF_ACCESS_KEY_SECRET"
"#,
        );
        env::set_var(AUTH_CONFIG_ENV, &path);
        let registry = AuthRegistry::load().unwrap();
        env::remove_var(AUTH_CONFIG_ENV);

        let resolved = registry
            .resolve_summary("https://api.data.igvf.org/reference-files/foo", None)
            .unwrap();

        assert_eq!(resolved.host, "api.data.igvf.org");
        assert_eq!(resolved.profile.unwrap().name, "igvf");

        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn test_remote_access_sends_basic_auth() {
        let _guard = test_env_lock()
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let root = env::temp_dir().join(format!(
            "seqcheck-auth-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(&root).unwrap();
        let path = write_config(
            &root,
            r#"
[profiles.local]
hosts = ["127.0.0.1"]
kind = "basic"
username_env = "SEQCHECK_TEST_USER"
password_env = "SEQCHECK_TEST_PASS"
"#,
        );
        env::set_var(AUTH_CONFIG_ENV, &path);
        env::set_var("SEQCHECK_TEST_USER", "alice");
        env::set_var("SEQCHECK_TEST_PASS", "secret");

        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        let server = thread::spawn(move || {
            let (mut stream, _) = listener.accept().unwrap();
            let mut buffer = [0_u8; 4096];
            let size = stream.read(&mut buffer).unwrap();
            let request = String::from_utf8_lossy(&buffer[..size]).to_ascii_lowercase();
            let authorized = request.contains("authorization: basic ywxpy2u6c2vjcmv0");
            let (status, body) = if authorized {
                ("200 OK", "AAAA\nCCCC\n")
            } else {
                ("401 Unauthorized", "missing auth\n")
            };
            let response = format!(
                "HTTP/1.1 {}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",
                status,
                body.len(),
                body
            );
            stream.write_all(response.as_bytes()).unwrap();
        });

        let access = RemoteAccess::load(Some("local")).unwrap();
        let text = access
            .with_reader(&format!("http://{}/barcodes.txt", addr), |mut reader| {
                let mut text = String::new();
                reader.read_to_string(&mut text)?;
                Ok(text)
            })
            .unwrap();

        env::remove_var(AUTH_CONFIG_ENV);
        env::remove_var("SEQCHECK_TEST_USER");
        env::remove_var("SEQCHECK_TEST_PASS");

        server.join().unwrap();

        assert_eq!(text, "AAAA\nCCCC\n");
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn test_remote_access_auto_profile_falls_back_to_anonymous_when_env_missing() {
        let _guard = test_env_lock()
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let root = env::temp_dir().join(format!(
            "seqcheck-auth-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(&root).unwrap();
        let path = write_config(
            &root,
            r#"
[profiles.local]
hosts = ["127.0.0.1"]
kind = "basic"
username_env = "SEQCHECK_TEST_USER"
password_env = "SEQCHECK_TEST_PASS"
"#,
        );
        env::set_var(AUTH_CONFIG_ENV, &path);
        env::remove_var("SEQCHECK_TEST_USER");
        env::remove_var("SEQCHECK_TEST_PASS");

        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        let server = thread::spawn(move || {
            let (mut stream, _) = listener.accept().unwrap();
            let mut buffer = [0_u8; 4096];
            let size = stream.read(&mut buffer).unwrap();
            let request = String::from_utf8_lossy(&buffer[..size]).to_ascii_lowercase();
            let authorized = request.contains("authorization: basic ");
            let body = "AAAA\nCCCC\n";
            let response = format!(
                "HTTP/1.1 200 OK\r\nX-Authorized: {}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",
                authorized,
                body.len(),
                body
            );
            stream.write_all(response.as_bytes()).unwrap();
        });

        let access = RemoteAccess::load(None).unwrap();
        let text = access
            .with_reader(&format!("http://{}/barcodes.txt", addr), |mut reader| {
                let mut text = String::new();
                reader.read_to_string(&mut text)?;
                Ok(text)
            })
            .unwrap();

        env::remove_var(AUTH_CONFIG_ENV);
        server.join().unwrap();

        assert_eq!(text, "AAAA\nCCCC\n");
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn test_summarize_http_body_compacts_and_truncates() {
        let summary = summarize_http_body("one   two\nthree ".repeat(80).as_str());

        assert!(summary.starts_with("one two three"));
        assert!(summary.ends_with("..."));
        assert!(summary.len() <= 203);
        assert_eq!(
            summarize_http_body(&format!("{}\u{00e9}\u{00e9}", "x".repeat(199))),
            format!("{}\u{00e9}...", "x".repeat(199))
        );
    }

    #[test]
    fn test_url_host_uses_transport_parsing() {
        assert_eq!(
            canonical_profile_host("b\u{00fc}cher.example").as_deref(),
            Some("xn--bcher-kva.example")
        );
        assert_eq!(canonical_profile_host("[::1]").as_deref(), Some("::1"));
        assert_eq!(
            canonical_profile_host("trusted.invalid?@other.invalid"),
            None
        );
        for url in [
            "http://127.0.0.1?@trusted.invalid",
            "http://127.0.0.1\\@trusted.invalid/spec",
        ] {
            assert_eq!(host_from_url(url).unwrap(), "127.0.0.1");
        }
        assert_eq!(
            host_from_url("https://trusted.invalid?x=1").unwrap(),
            "trusted.invalid"
        );
        assert_eq!(host_from_url("http://[::1]:8080/path").unwrap(), "::1");
        assert_eq!(
            host_from_url("https://b\u{00fc}cher.example/path").unwrap(),
            "xn--bcher-kva.example"
        );
    }

    #[test]
    fn test_query_and_backslash_cannot_send_another_hosts_credentials() {
        let _guard = test_env_lock()
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        env::set_var("SEQCHECK_HOST_TEST_USER", "dummy");
        env::set_var("SEQCHECK_HOST_TEST_PASS", "dummy");
        let mut access = RemoteAccess::anonymous();
        access.registry.profiles.insert(
            "trusted".into(),
            AuthProfile {
                hosts: vec!["trusted.invalid".into()],
                kind: AuthKind::Basic,
                username_env: "SEQCHECK_HOST_TEST_USER".into(),
                password_env: "SEQCHECK_HOST_TEST_PASS".into(),
            },
        );
        for suffix in ["?@trusted.invalid", "\\@trusted.invalid/spec"] {
            let listener = TcpListener::bind("127.0.0.1:0").unwrap();
            let url = format!("http://{}{suffix}", listener.local_addr().unwrap());
            let server = thread::spawn(move || {
                let (mut stream, _) = listener.accept().unwrap();
                let mut reader = std::io::BufReader::new(stream.try_clone().unwrap());
                let mut request = String::new();
                loop {
                    let mut line = String::new();
                    std::io::BufRead::read_line(&mut reader, &mut line).unwrap();
                    if line == "\r\n" || line.is_empty() {
                        break;
                    }
                    request.push_str(&line);
                }
                stream
                    .write_all(
                        b"HTTP/1.1 200 OK\r\nContent-Length: 1\r\nConnection: close\r\n\r\nX",
                    )
                    .unwrap();
                request
            });
            access
                .with_reader(&url, |mut reader| {
                    let mut text = String::new();
                    reader.read_to_string(&mut text)?;
                    Ok(())
                })
                .unwrap();
            assert!(!server
                .join()
                .unwrap()
                .to_ascii_lowercase()
                .contains("authorization:"));
        }
        env::remove_var("SEQCHECK_HOST_TEST_USER");
        env::remove_var("SEQCHECK_HOST_TEST_PASS");
    }

    #[test]
    fn test_init_profile_creates_config_file() {
        let _guard = test_env_lock()
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let root = env::temp_dir().join(format!(
            "seqcheck-auth-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let path = root.join("config").join("auth.toml");
        env::set_var(AUTH_CONFIG_ENV, &path);

        let output = init_profile(
            "igvf",
            AuthProfile {
                hosts: vec!["api.data.igvf.org".to_string(), "data.igvf.org".to_string()],
                kind: AuthKind::Basic,
                username_env: "IGVF_ACCESS_KEY_ID".to_string(),
                password_env: "IGVF_ACCESS_KEY_SECRET".to_string(),
            },
        )
        .unwrap();

        env::remove_var(AUTH_CONFIG_ENV);

        assert!(output.created_config);
        assert!(!output.updated_profile);
        assert!(path.exists());

        let registry = AuthRegistry {
            location: ConfigLocation {
                path: Some(path.clone()),
                source: "test".to_string(),
                exists: true,
            },
            profiles: load_profiles(&ConfigLocation {
                path: Some(path.clone()),
                source: "test".to_string(),
                exists: true,
            })
            .unwrap(),
        };
        assert_eq!(registry.profile_summaries().len(), 1);
        assert_eq!(registry.profile_summaries()[0].name, "igvf");

        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn test_init_profile_updates_existing_profile() {
        let _guard = test_env_lock()
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let root = env::temp_dir().join(format!(
            "seqcheck-auth-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(&root).unwrap();
        let path = write_config(
            &root,
            r#"
[profiles.igvf]
hosts = ["api.data.igvf.org"]
kind = "basic"
username_env = "OLD_USER"
password_env = "OLD_PASS"
"#,
        );
        env::set_var(AUTH_CONFIG_ENV, &path);

        let output = init_profile(
            "igvf",
            AuthProfile {
                hosts: vec!["api.data.igvf.org".to_string(), "data.igvf.org".to_string()],
                kind: AuthKind::Basic,
                username_env: "IGVF_ACCESS_KEY_ID".to_string(),
                password_env: "IGVF_ACCESS_KEY_SECRET".to_string(),
            },
        )
        .unwrap();

        env::remove_var(AUTH_CONFIG_ENV);

        assert!(!output.created_config);
        assert!(output.updated_profile);

        let config = read_config_file(&path).unwrap();
        let profile = config.profiles.get("igvf").unwrap();
        assert_eq!(
            profile.hosts,
            vec!["api.data.igvf.org".to_string(), "data.igvf.org".to_string()]
        );
        assert_eq!(profile.username_env, "IGVF_ACCESS_KEY_ID");
        assert_eq!(profile.password_env, "IGVF_ACCESS_KEY_SECRET");

        fs::remove_dir_all(root).unwrap();
    }
}
