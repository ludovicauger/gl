module mappings_mod
    use dbase_kinds_mod
    use ll_mod

    type,abstract ::  mapping
        character(len=strlen)           :: colname = ""
        integer(kind=jpin)              :: coltype = -1
    end type mapping

    type,extends(mapping)  :: autoinc_mapping
        logical                         :: inc_by_report = .false.
        logical                         :: inc_by_datum  = .false.
        logical                         :: inc_by_row    = .false.
    end type autoinc_mapping

    type, extends(mapping) :: constant_mapping
        real(kind=jprl)                 :: value = ODB_REAL_MDI
        logical                         :: is_mdi = .false.
    end type constant_mapping

    type, extends(mapping) :: variable_mapping
        character(len=strlen)           :: varname = ""
        character(len=1)                :: dim_labels(5)       ! dimension names
        integer(kind=jpin)              :: dim_ids(5)        ! dimension ids
        integer(kind=jpin)              :: const_dim_vals(5) ! values of constant dimensions
        integer(kind=jpin)              :: ndims
    end type variable_mapping

    type, extends(mapping) :: function_mapping
        character(len=strlen)           :: function_name = ""
        type(ll)                        :: function_arguments
    end type function_mapping

end module mappings_mod

