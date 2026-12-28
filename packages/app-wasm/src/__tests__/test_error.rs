#[cfg(test)]
mod tests {
  use crate::error::{ErrorCode, ErrorResponse};
  use eyre::{Report, WrapErr};
  use helpers::invalid_config;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::any::Any;
  use std::panic::{catch_unwind, panic_any};
  use treetime::build::error::TreeBuildError;
  use treetime_utils::io::json::{JsonPretty, json_write_str};
  use treetime_utils::{make_report, o, vec_of_owned};

  #[rustfmt::skip]
  #[rstest]
  #[case::invalid_config(invalid_config(),                                  ErrorCode::Execution, ErrorCode::InvalidConfig)]
  #[case::fallback(      make_report!("disk full"),                         ErrorCode::Execution, ErrorCode::Execution)]
  #[case::under_context( invalid_config().wrap_err("When checking the run"), ErrorCode::Internal,  ErrorCode::InvalidConfig)]
  #[case::input_error(   Report::new(TreeBuildError::TooFewSequences { count: 1 }), ErrorCode::Execution, ErrorCode::InvalidInput)]
  #[trace]
  fn test_error_code_classifies_the_marked_errors(
    #[case] report: Report,
    #[case] fallback: ErrorCode,
    #[case] expected: ErrorCode,
  ) {
    assert_eq!(expected, ErrorCode::of(&report, fallback));
  }

  #[test]
  fn test_error_response_splits_the_message_from_its_causes() {
    let report = Err::<(), _>(make_report!("bad title"))
      .wrap_err("When renaming the run")
      .wrap_err("When updating run `a`")
      .unwrap_err();
    let expected = ErrorResponse {
      code: ErrorCode::Internal,
      message: o!("When updating run `a`"),
      causes: vec_of_owned!["When renaming the run", "bad title"],
      problems: None,
    };
    assert_eq!(expected, ErrorResponse::from_report(&report, ErrorCode::Internal));
  }

  #[test]
  fn test_error_response_of_an_invalid_config_locates_its_problems() {
    let response = ErrorResponse::from_report(&invalid_config(), ErrorCode::Execution);
    assert_eq!(
      (ErrorCode::InvalidConfig, 1),
      (response.code, response.problems.map_or(0, |problems| problems.len()))
    );
  }

  #[test]
  fn test_error_response_serializes_the_code_in_kebab_case() {
    let response = ErrorResponse {
      code: ErrorCode::InvalidInput,
      message: o!("bad file"),
      causes: vec![],
      problems: None,
    };
    assert_eq!(
      r#"{"code":"invalid-input","message":"bad file","causes":[]}"#,
      json_write_str(&response, JsonPretty(false)).unwrap()
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::formatted_message( catch_unwind(|| panic!("index {} out of range", 3)).unwrap_err(), vec_of_owned!["index 3 out of range"])]
  #[case::static_message(    catch_unwind(|| panic!("static message")).unwrap_err(),           vec_of_owned!["static message"])]
  #[case::payload_not_a_text(catch_unwind(|| panic_any(1_u8)).unwrap_err(),                     vec![])]
  #[trace]
  fn test_error_response_from_panic_keeps_the_panic_message(
    #[case] payload: Box<dyn Any + Send>,
    #[case] causes: Vec<String>,
  ) {
    let expected = ErrorResponse {
      code: ErrorCode::Internal,
      message: o!("the operation stopped after an internal error"),
      causes,
      problems: None,
    };
    assert_eq!(expected, ErrorResponse::from_panic(payload.as_ref()));
  }

  mod helpers {
    use app_commands::config::source::{ConfigSource, parse_config_document};
    use eyre::Report;

    pub(super) fn invalid_config() -> Report {
      let text = "tree: [";
      parse_config_document(&ConfigSource::new("config.yaml", text), text).unwrap_err()
    }
  }
}
