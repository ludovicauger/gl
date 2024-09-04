 SUBROUTINE fill_toc(gid)

  !
  ! Create a type for iterating the grib_api index
  !
  ! Ulf Andrae, SMHI, 2010-2018
  !

  USE glkind,           ONLY : jpim,jprb
  USE typez,            ONLY : grib_api_key
  USE grib_api_list,    ONLY : glist,glist_maxkey, &
                               lmakemean,lgribinfo, print_grib_api_key
  USE namelist_control, ONLY : nobits_default,lignore_shortname
  USE grib_api, ONLY : grib_get,grib_index_create, &
                       grib_index_select,grib_index_get, &
                       grib_index_get_size,grib_index_release, &
                       grib_new_from_index,grib_set,grib_success, &
                       grib_release

  IMPLICIT NONE

  ! GRIB_API search settings
  INTEGER, PARAMETER :: nie  = 7 ! Number of index entries
  INTEGER, PARAMETER :: clen = 100

  ! List of keys to index over
  CHARACTER(LEN=clen), TARGET ::      &
  cin(nie) = &
             (/'editionNumber                  ',     &
               'dataDate                       ',     &
               'dataTime                       ',     &
               'typeOfLevel                    ',     &
               'level                          ',     &
               'shortName                      ',     &
               'perturbationNumber             '/)
 
  ! Type 
  ! 1 Integer
  ! 2 Character
  INTEGER, TARGET :: tin(nie)  = (/1,1,1,2,1,2,2/)


  ! Input
  INTEGER(KIND=jpim), INTENT(IN) :: gid   ! GRIB header ID

  ! Local
  TYPE gt
    INTEGER(KIND=jpim)           :: t
    INTEGER(KIND=jpim),  POINTER :: v(:)
    CHARACTER(LEN=clen), POINTER :: c(:)
  END TYPE gt

  TYPE(gt), ALLOCATABLE :: gi(:)

  INTEGER(KIND=jpim), ALLOCATABLE :: nies(:),csvi(:)
  INTEGER(KIND=jpim) :: i,j,k,ierr,idx,igrib, &
                        uotr,ibitmap
  CHARACTER(LEN=200)   :: ctmp

  REAL(KIND=jprb), ALLOCATABLE :: fld(:)
  REAL(KIND=jprb) :: gmisval

  LOGICAL :: lmask

  TYPE(grib_api_key), POINTER :: key

  !-------------------------------------------------------------

  IF ( lgribinfo ) WRITE(6,*)'Fill TOC'

  !
  ! Create index with or without shortname.
  ! Check if perturbationNumber is present in all records, if not ignore it.
  !
 
  IF ( lignore_shortname ) THEN
   cin(nie-1) = 'indicatorOfParameter'
   tin(nie-1) = 1
  ENDIF

  ALLOCATE(gi(nie),nies(nie),csvi(nie))

  !
  ! Create a list of keys to be used in the index
  !
  IF ( lgribinfo ) WRITE(6,*)'Create index using:',TRIM(cin(1))
  ctmp = TRIM(cin(1))
  DO i=2,nie
   IF ( lgribinfo ) WRITE(6,*)'Create index using:',TRIM(cin(i))
   ctmp = TRIM(ctmp)//','//TRIM(cin(i))
  ENDDO

  CALL grib_index_create(idx,glist(gid)%fname,TRIM(ctmp),ierr)

  IF (lgribinfo) WRITE(6,*)'grib_index created'

  IF ( ierr /= 0 ) CALL abort 

  glist(gid)%idx = idx

  DO i=1,nie

    !
    ! Loop over all keys and find their number and names
    !

    CALL grib_index_get_size(idx,cin(i),nies(i))
    IF ( lgribinfo ) WRITE(6,*)cin(i),':',nies(i)

    gi(i)%t = tin(i)

    SELECT CASE(gi(i)%t)
    CASE(1)
       ALLOCATE(gi(i)%v(nies(i)))
       CALL grib_index_get(idx,cin(i),gi(i)%v,ierr)
    CASE(2)
       ALLOCATE(gi(i)%c(nies(i)))
       CALL grib_index_get(idx,cin(i),gi(i)%c,ierr)
    CASE DEFAULT
       WRITE(6,*)'Unknown type',tin(i)
       CALL abort
    END SELECT 
    IF ( ierr /= 0 ) CALL abort

  ENDDO

  csvi = 1

  ! Select keys
  DO i=1,nie
     SELECT CASE(gi(i)%t)
     CASE(1)
       CALL grib_index_select(idx,cin(i),gi(i)%v(csvi(i)),ierr)
     CASE(2)
       CALL grib_index_select(idx,cin(i),gi(i)%c(csvi(i)),ierr)
     END SELECT
     IF ( ierr /= 0 ) CALL abort
  ENDDO

  k  = 0
  SEARCH_LOOP : DO 

     ! Loop over all keys and store the ones with data

     CALL grib_new_from_index(idx,igrib,ierr)

     DO WHILE (ierr == grib_success)

        k = k + 1

        IF ( k > glist_maxkey ) THEN
           WRITE(6,*)'Increase glist_maxkey in module_grib_api_head',k
           CALL abort
        ENDIF

        ! Create pointer for easier reading
        key =>  glist(gid)%key(k)

        key%levtype = ""

        CALL grib_get(igrib,'editionNumber'       ,key%gv       )
        IF ( lignore_shortname ) THEN
         CALL grib_get(igrib,'indicatorOfParameter',key%pid)
        ELSE
         CALL grib_get(igrib,'shortName'           ,key%shortname)
        ENDIF

        CALL grib_get(igrib,'dataDate'            ,key%date     )
        CALL grib_get(igrib,'dataTime'            ,key%time     )
        key%time = key%time * 100
        CALL grib_get(igrib,'indicatorOfUnitOfTimeRange'    ,uotr     )
        SELECT CASE(uotr)
          CASE ( 0)
           key%stepUnits='m'
          CASE ( 1)
           key%stepUnits='h'
          CASE (13,14)
           key%stepUnits='15m'
           IF ( key%gv == 2 .AND. uotr == 13) &
           key%stepUnits='s'
          CASE DEFAULT
           WRITE(6,*)'Unknown unitOfTimeRange:',uotr
           CALL abort
        END SELECT
        CALL grib_set(igrib,'stepUnits'           ,key%stepUnits)
        CALL grib_get(igrib,'endStep'             ,key%endstep  )
        CALL grib_set(igrib,'stepUnits'           ,key%stepUnits)
        CALL grib_get(igrib,'stepType'            ,key%stepType )
        CALL grib_get(igrib,'startStep'           ,key%startstep)
        CALL grib_get(igrib,'typeOfLevel'         ,key%levtype  )
        CALL grib_get(igrib,'level'               ,key%level    )
        CALL grib_get(igrib,'units'               ,key%unit     )
        CALL grib_get(igrib,'productDefinitionTemplateNumber', &
                      key%pdtn)

        CALL grib_get(igrib,'perturbationNumber'  ,key%member   ,ierr)
        IF ( ierr /= 0 ) THEN
          key%member  = -1 
          key%nmember = 0
        ELSE
          CALL grib_get(igrib,'numberOfForecastsInEnsemble', key%nmember)
          CALL grib_get(igrib,'typeOfEnsembleForecast', key%tmember ,ierr)
        ENDIF

        IF ( lmakemean ) THEN 
           CALL grib_get(igrib,'numberOfPoints',i)
           ALLOCATE(fld(i))
           CALL grib_get(igrib,'values',fld)
           ! Check for a bitmap
           CALL grib_get(igrib,'bitmapPresent',ibitmap)
           lmask=.FALSE.
           IF ( ibitmap == 1 ) THEN
             CALL grib_get(igrib,'missingValue',gmisval)
             lmask=.TRUE.
           ENDIF
           CALL calc_fld_stat(i,1,fld,gmisval,lmask, &
           key%fmin,key%fmen,key%fmax,key%fstd,key%nmiss)
           DEALLOCATE(fld)
        ENDIF

        IF ( key%gv == 1 ) THEN
           CALL grib_get(igrib,'timeRangeIndicator'  ,key%tri      )
           CALL grib_get(igrib,'table2Version'       ,key%t2v      )
           CALL grib_get(igrib,'indicatorOfParameter',key%pid      )
           CALL grib_get(igrib,'name'                ,key%desc     )
           CALL grib_get(igrib,'units'               ,key%unit     )
        ELSE
           key%t2v  = -1
           key%pid  = -1
           key%tri  = -1
           CALL grib_get(igrib,'parameterUnits' ,key%unit     )
           CALL grib_get(igrib,'parameterName'  ,key%desc     )
        ENDIF

        ! Don't yet know how to treat the packing
        CALL grib_get(igrib,'bitsPerValue'            ,key%nbit,ierr)
        IF ( ierr /= grib_success ) key%nbit = nobits_default

        CALL grib_get(igrib,'marsType'            ,key%marstype,ierr)
        IF ( ierr /= grib_success ) key%marstype = -1 

       ! Get U/V reference but set it to -1 for non wind fields
        CALL grib_get(igrib,'uvRelativeToGrid'    ,key%uvrelativetogrid,ierr)
        CALL is_this_a_vector_field(key)

        !
        ! Store location of U,V and arbitrary other field for staggering
        ! identification
        !

        IF ( glist(gid)%u_ind == 0 .OR. &
             glist(gid)%v_ind == 0 .OR. &
             glist(gid)%o_ind <= 0  ) THEN
               
          ! U
          IF ( ( glist(gid)%u_ind == 0 .OR. glist(gid)%o_ind == 0 ) .AND. &
               TRIM(key%shortname) == 'u' ) THEN

            ! Directly log hybrid levels, indirectly log non-hybrid
            IF ( TRIM(key%levtype) == 'hybrid'    .AND. &
                 key%level <= glist(gid)%geo%nlev .AND. &
                 glist(gid)%u_ind == 0 ) THEN
              glist(gid)%u_ind=k
            ENDIF
            IF ( glist(gid)%o_ind == 0 ) THEN
              glist(gid)%o_ind=-1*k
            ENDIF

          ! V
          ELSEIF ( ( glist(gid)%v_ind == 0 .OR. glist(gid)%o_ind == 0 ) .AND. &
                   TRIM(key%shortname) == 'v' ) THEN

            ! Directly log hybrid levels, indirectly log non-hybrid
            IF ( TRIM(key%levtype) == 'hybrid'    .AND. &
                 key%level <= glist(gid)%geo%nlev .AND. &
                 glist(gid)%v_ind == 0 ) THEN
              glist(gid)%v_ind=k
            ENDIF
            IF ( glist(gid)%o_ind == 0 ) THEN
              glist(gid)%o_ind=-1*k
            ENDIF

          ! Any other field
          ELSEIF ( glist(gid)%o_ind <= 0 .AND.                                          &
                   .NOT. ( TRIM(key%shortname) == 'u' .OR. TRIM(key%shortname) == 'v' ) &
             .AND. .NOT. ( key%pid == 254 .AND. key%levtype == 'hybrid' ) ) THEN

            glist(gid)%o_ind=k

          ENDIF

        ENDIF

        ! Get the next message
        CALL grib_release(igrib)
        CALL grib_new_from_index(idx,igrib,ierr)

     ENDDO 
     CALL grib_release(igrib)

     DO i=nie,1,-1

        ! Create a new search
         
        IF ( csvi(i) < nies(i) ) THEN
          csvi(i) = csvi(i) + 1
          SELECT CASE(gi(i)%t)
          CASE(1)
            CALL grib_index_select(idx,cin(i),gi(i)%v(csvi(i)),ierr)
          CASE(2)
            CALL grib_index_select(idx,cin(i),gi(i)%c(csvi(i)),ierr)
          END SELECT

          DO j=i+1,nie
             csvi(j) = 1
             SELECT CASE(gi(j)%t)
             CASE(1)
               CALL grib_index_select(idx,cin(j),gi(j)%v(csvi(j)),ierr)
             CASE(2)
               CALL grib_index_select(idx,cin(j),gi(j)%c(csvi(j)),ierr)
             END SELECT
          ENDDO

          CYCLE SEARCH_LOOP

        ENDIF

     ENDDO
     EXIT SEARCH_LOOP
     
  ENDDO SEARCH_LOOP

  ! If only U / V fields were found, o_ind will be negative,
  !    make this positive to point at a real field.
  IF ( glist(gid)%o_ind < 0 ) THEN
     glist(gid)%o_ind=-1*glist(gid)%o_ind
  ELSEIF ( glist(gid)%o_ind == 0 ) THEN
     WRITE(6,*)'Stupid programmer, o_ind not set in fill_geo'
     CALL abort
  ENDIF

  ! Clear memory
  DO i=1,nie
    SELECT CASE(gi(i)%t)
     CASE(1)
       DEALLOCATE(gi(i)%v)
     CASE(2)
       DEALLOCATE(gi(i)%c)
    END SELECT
  ENDDO

  glist(gid)%nkey = k
  glist(gid)%key_filled = .TRUE.

  ! Clear memory
  NULLIFY(key)
  DEALLOCATE(gi,nies,csvi)

  RETURN

END SUBROUTINE fill_toc
