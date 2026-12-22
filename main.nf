#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { EFI_DB_BUILD } from "./workflows/efi_db_build"


workflow {
    EFI_DB_BUILD()
}
