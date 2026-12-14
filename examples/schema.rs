fn main() {
    use cave_closure::{compass, json};
    let schema = match std::env::args().nth(1).as_deref() {
        Some("result") => json::result_schema(),
        Some("compass-input") => serde_json::json!(schemars::schema_for!(compass::CompassInput)),
        Some("compass-result") => serde_json::json!(schemars::schema_for!(compass::CompassReport)),
        _ => json::input_schema(),
    };
    println!("{}", serde_json::to_string_pretty(&schema).unwrap());
}
