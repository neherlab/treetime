#[cfg(test)]
mod tests {
  use crate::__tests__::test_routes::tests::helpers::{app, app_with_upload_limit, create_deferred, data_dir, request};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::json;
  use std::path::{Path, PathBuf};

  #[tokio::test(flavor = "multi_thread", worker_threads = 2)]
  async fn test_routes_upload_over_the_limit_names_the_limit() {
    let test = app_with_upload_limit(1000);
    let (_, record) = request(
      &test,
      "POST",
      "/api/runs",
      Some(json!({ "command": "clock", "config": {}, "defer_start": true })),
    )
    .await;
    let id = record["id"].as_str().unwrap().to_owned();
    let small = test.upload(&id, "a.nwk", vec![b'x'; 600]).await;
    let too_much = test.upload(&id, "b.nwk", vec![b'x'; 600]).await;
    let same_name = test.upload(&id, "a.nwk", vec![b'x'; 400]).await;
    assert_eq!(
      (
        200,
        413,
        json!("the inputs of a run are limited to 1000 bytes in total; `b.nwk` does not fit"),
        200
      ),
      (small.0, too_much.0, too_much.1["message"].clone(), same_name.0)
    );
    let (status, body) = test.upload(&id, "..", vec![b'x'; 1]).await;
    assert_eq!(400, status, "{body}");
  }

  #[tokio::test(flavor = "multi_thread", worker_threads = 2)]
  async fn test_routes_released_upload_frees_its_space_under_the_limit() {
    let test = app_with_upload_limit(1000);
    let id = create_deferred(&test).await;
    let first = test.upload(&id, "aligned.fasta", vec![b'x'; 600]).await;

    let released = test.release(&id, first.1["path"].as_str().unwrap()).await;
    let replacement = test.upload(&id, "aligned.fasta", vec![b'x'; 600]).await;

    assert_eq!((200, 200), (released.0, replacement.0), "{}", replacement.1);
  }

  #[tokio::test(flavor = "multi_thread", worker_threads = 2)]
  async fn test_routes_upload_that_replaces_an_upload_needs_room_for_the_new_file_only() {
    let test = app_with_upload_limit(1000);
    let id = create_deferred(&test).await;
    let first = test.upload(&id, "aligned.fasta", vec![b'x'; 600]).await;
    let first_path = first.1["path"].as_str().unwrap();

    let without = test.upload(&id, "aligned.fasta", vec![b'x'; 600]).await;
    let with = test
      .upload_replacing(&id, "aligned.fasta", &[first_path], vec![b'x'; 600])
      .await;

    assert_eq!((413, 200), (without.0, with.0), "{}", with.1);
  }

  #[tokio::test(flavor = "multi_thread", worker_threads = 2)]
  async fn test_routes_upload_rejects_a_replaced_path_outside_the_uploads_of_the_run() {
    let test = app();
    let id = create_deferred(&test).await;
    let outside = data_dir().join("zika/20/tree.nwk");

    let (status, body) = test
      .upload_replacing(&id, "tree.nwk", &[outside.to_str().unwrap()], b"(A,B);".to_vec())
      .await;

    assert_eq!(400, status, "{body}");
  }

  #[rstest]
  #[case::other_folder("tree.nwk")]
  #[case::parent_folder("../../etc/passwd")]
  #[case::folder_itself("1")]
  #[tokio::test(flavor = "multi_thread", worker_threads = 2)]
  async fn test_routes_release_rejects_a_path_outside_the_uploads_of_the_run(#[case] relative: &str) {
    let test = app();
    let id = create_deferred(&test).await;
    let uploaded = test.upload(&id, "tree.nwk", b"(A,B);".to_vec()).await;
    let inputs = PathBuf::from(uploaded.1["path"].as_str().unwrap())
      .parent()
      .and_then(Path::parent)
      .unwrap()
      .to_path_buf();

    let (status, body) = test.release(&id, inputs.join(relative).to_str().unwrap()).await;
    let still_there = PathBuf::from(uploaded.1["path"].as_str().unwrap()).is_file();

    assert_eq!((400, true), (status, still_there), "{body}");
  }

  #[tokio::test(flavor = "multi_thread", worker_threads = 2)]
  async fn test_routes_release_rejects_an_upload_of_a_started_run() {
    let test = app();
    let id = create_deferred(&test).await;
    let tree = test
      .upload(
        &id,
        "tree.nwk",
        std::fs::read(data_dir().join("zika/20/tree.nwk")).unwrap(),
      )
      .await;
    let (status, _) = request(
      &test,
      "POST",
      &format!("/api/runs/{id}/start"),
      Some(json!({ "config": { "tree": tree.1["path"] } })),
    )
    .await;
    assert_eq!(200, status);

    let (status, body) = test.release(&id, tree.1["path"].as_str().unwrap()).await;
    let kept = PathBuf::from(tree.1["path"].as_str().unwrap()).is_file();

    assert_eq!((409, true), (status, kept), "{body}");
  }
}
