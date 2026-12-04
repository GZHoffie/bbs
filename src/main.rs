use clap::Parser;
use std::process;

use bbs::cmdline::Cli;
use bbs::consensus;

fn main() {
    let cli = Cli::parse();
    if let Err(err) = cli.validate() {
        eprintln!("Error: {}", err);
        process::exit(1);
    }
    if let Err(err) = consensus::consensus(cli) {
        eprintln!("Error: {}", err);
        process::exit(1);
    }
}