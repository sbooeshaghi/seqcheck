fn main() {
    if let Err(err) = seqcheck::run() {
        eprintln!("error: {err:#}");
        std::process::exit(
            if err.downcast_ref::<seqcheck::report::QcFailure>().is_some() {
                3
            } else {
                1
            },
        );
    }
}
