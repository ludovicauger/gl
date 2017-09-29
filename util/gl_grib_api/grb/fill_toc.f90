 SUBROUTINE fill_toc(gid)

  !
  ! Create a type for iterating the grib_api index
  !
  ! Ulf Andrae, SMHI, 2010
  !

  USE glkind, ONLY : jpim,jprb
  USE grib_api
  USE grib_api_list
  USE namelist_control, ONLY : nobits_default,lignore_shortname

  IMPLICIT NONE

  ! GRIB_API search settings
  INTEGER, PARAMETER :: niefl= 10 ! Number of index entries
  INTEGER, PARAMETER :: nieis = 9 ! Number of index entries no shortname
  INTEGER, PARAMETER :: clen = 100

  ! List of keys to index over
  CHARACTER(LEN=clen), TARGET ::      &
  cinfl(niefl) = &
             (/'editionNumber     ',     &
               'dataDate          ',     &
               'dataTime          ',     &
               'startStep         ',     &
               'endStep           ',     &
               'typeOfLevel       ',     &
               'shortName         ',     &
               'timeRangeIndicator',     &
               'level             ',     &
               'perturbationNumber'/)
 
  ! List of keys to index over
  CHARACTER(LEN=clen), TARGET ::      &
  cinis(nieis) = &
             (/'editionNumber       ',     &
               'dataDate            ',     &
               'dataTime            ',     &
               'startStep           ',     &
               'endStep             ',     &
               'typeOfLevel         ',     &
               'indicatorOfParameter',     &
               'timeRangeIndicator  ',     &
               'level               '/)
 
  ! Type 
  ! 1 Integer
  ! 2 Character
  INTEGER, TARGET :: tinfl(niefl)  = (/1,1,1,1,1,2,2,1,1,1/)
  INTEGER, TARGET :: tinis(nieis)  = (/1,1,1,1,1,2,1,1,1/)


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
  INTEGER(KIND=jpim) :: i,j,k,ierr,idx,igrib,k_last,kk, &
                        nie_used,pdtn,ntries
  INTEGER(KIND=jpim), POINTER :: tin(:) => null() 
  CHARACTER(LEN=200)   :: ctmp
  CHARACTER(LEN=clen), POINTER :: cin(:) => null()

  REAL(KIND=jprb), ALLOCATABLE :: fld(:)

  LOGICAL :: ldebug

  TYPE(grib_api_key), POINTER :: key

  !-------------------------------------------------------------

  IF ( lignore_shortname ) THEN
   nie_used=nieis
   cin => cinis
   tin => tinis
  ELSE
   nie_used=niefl
   cin => cinfl
   tin => tinfl
  ENDIF
  ntries = 0

  ALLOCATE(gi(nie_used),nies(nie_used),csvi(nie_used))

  CREATE_INDEX : DO WHILE ( ntries < 2 )
   ! Create a list of keys to be used in the index
   !
   ctmp = TRIM(cin(1))
   DO i=2,nie_used
    ctmp = TRIM(ctmp)//','//TRIM(cin(i))
   ENDDO
   ntries = ntries + 1
  
   CALL grib_index_create(idx,glist(gid)%fname,TRIM(ctmp),ierr)

   IF ( ierr /= 0 ) CALL abort 

   glist(gid)%idx = idx

   DO i=1,nie_used

    !
    ! Loop over all keys and find their number and names
    !

    CALL grib_index_get_size(idx,cin(i),nies(i))

    gi(i)%t = tin(i)

    SELECT CASE(gi(i)%t)
    CASE(1)
       ALLOCATE(gi(i)%v(nies(i)))
       CALL grib_index_get(idx,cin(i),gi(i)%v,ierr)
       IF ( ierr /= 0 ) gi(i)%v = -1
       IF (.NOT. lignore_shortname .AND. &
           (ALL(gi(i)%v==1)  .OR. &
            ANY(gi(i)%v==1)  .AND. &
            ANY(gi(i)%v==2)) .AND. &
                 i == 1      .AND. &
            ntries == 1      .OR.  &
            ierr /= 0 ) THEN
         ! If this is a mixture of GRIB1/GRIB2 we do not search for EPS info
         ! Same if an error occurs...

         CALL grib_index_release(idx) 
         DEALLOCATE(gi(i)%v)
         nie_used = nie_used-1
         CYCLE CREATE_INDEX
       ENDIF
    CASE(2)
       ALLOCATE(gi(i)%c(nies(i)))
       CALL grib_index_get(idx,cin(i),gi(i)%c,ierr)
       IF ( ierr /= 0 ) gi(i)%c = '#'
    CASE DEFAULT
       WRITE(6,*)'Unknown type',tin(i)
       CALL abort
    END SELECT 

   ENDDO

  ENDDO CREATE_INDEX
  !

  csvi = 1

  ! Select keys
  DO i=1,nie_used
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

     kk = 0

     ldebug = .FALSE.
     DO WHILE (ierr /= grib_end_of_index)

        k = k + 1
        IF ( kk > 0 .AND. .NOT. ldebug )  THEN
          k_last=k-1
          ldebug = .TRUE.
        ENDIF

        IF ( k > glist_maxkey ) THEN
           WRITE(6,*)'Increase glist_maxkey in module_grib_api_head',k
           CALL abort
        ENDIF

        ! Create pointer for easier reading
        key =>  glist(gid)%key(k)

        key%levtype = ""

        key%stepUnits="#"
        CALL grib_get(igrib,'editionNumber'       ,key%gv       )
        IF ( lignore_shortname ) THEN
         CALL grib_get(igrib,'indicatorOfParameter',key%pid)
        ELSE
         CALL grib_get(igrib,'shortName'           ,key%shortname)
        ENDIF
        CALL grib_get(igrib,'startStep'           ,key%startstep)
        CALL grib_get(igrib,'endStep'             ,key%endstep  )
        CALL grib_get(igrib,'stepUnits'           ,key%stepUnits)
        CALL grib_get(igrib,'dataDate'            ,key%date     )
        CALL grib_get(igrib,'dataTime'            ,key%time     )
        CALL grib_get(igrib,'typeOfLevel'         ,key%levtype  )
        CALL grib_get(igrib,'level'               ,key%level    )
        CALL grib_get(igrib,'timeRangeIndicator'  ,key%tri      )
        CALL grib_get(igrib,'units'               ,key%unit     )
        CALL grib_get(igrib,'productDefinitionTemplateNumber', &
                      pdtn)

        SELECT CASE(pdtn)
        CASE(1,11)
          CALL grib_get(igrib,'perturbationNumber'  ,key%member   ,ierr)
          IF ( ierr /= 0 ) THEN
            key%member = -1 
          ELSE
            CALL grib_get(igrib,'numberOfForecastsInEnsemble', key%nmember)
          ENDIF
        CASE DEFAULT
          key%member  = -1 
          key%nmember = 0
        END SELECT 

        IF ( lmakemean ) THEN 
           CALL grib_get(igrib,'numberOfPoints',i)
           ALLOCATE(fld(i))
           CALL grib_get(igrib,'values',fld)
           key%fmax = MAXVAL(fld)
           key%fmin = MINVAL(fld)
           key%fmen = SUM(fld)/FLOAT(i)
           key%fstd = SQRT( ABS(SUM((fld)**2)/FLOAT(i) - ( SUM(fld)/FLOAT(i) )**2) )
           DEALLOCATE(fld)
        ENDIF


        IF ( key%gv == 1 ) THEN
           CALL grib_get(igrib,'table2Version'       ,key%t2v      )
           CALL grib_get(igrib,'indicatorOfParameter',key%pid      )
           CALL grib_get(igrib,'name'                ,key%desc     )
           CALL grib_get(igrib,'units'               ,key%unit     )
        ELSE
           key%t2v  = -1
           key%pid  = -1
           CALL grib_get(igrib,'parameterUnits' ,key%unit     )
           CALL grib_get(igrib,'parameterName'  ,key%desc     )
        ENDIF

        ! Don't yet know how to treat the packing
        CALL grib_get(igrib,'bitsPerValue'            ,key%nbit,ierr)
        IF ( ierr /= grib_success ) key%nbit = nobits_default

        CALL grib_get(igrib,'marsType'            ,key%marstype,ierr)
        IF ( ierr /= grib_success ) key%marstype = -1 

        !
        ! Store location of U,V and arbitrary other field for staggering
        ! identification
        !

        IF ( glist(gid)%u_ind == 0 .OR. &
             glist(gid)%v_ind == 0 .OR. &
             glist(gid)%o_ind == 0  ) THEN
               
          ! U
          IF ( glist(gid)%u_ind == 0         .AND.  &
               TRIM(key%shortname) == 'u'    .AND.  &
               TRIM(key%levtype) == 'hybrid' .AND.  &
               key%level <= glist(gid)%geo%nlev ) THEN

            
            glist(gid)%u_ind=k

          ! V
          ELSEIF ( glist(gid)%v_ind == 0         .AND.  &
                   TRIM(key%shortname) == 'v'    .AND.  &
                   TRIM(key%levtype) == 'hybrid' .AND.  &
                   key%level <= glist(gid)%geo%nlev ) THEN

            glist(gid)%v_ind=k

          ! Any other field
          ELSEIF ( glist(gid)%o_ind == 0 .AND.                                          &
                   .NOT. ( TRIM(key%shortname) == 'u' .OR. TRIM(key%shortname) == 'v' ) &
             .AND. .NOT. ( key%pid == 254 .AND. key%levtype == 'hybrid' ) ) THEN

            glist(gid)%o_ind=k

          ENDIF

        ENDIF

        ! Get the next message
        CALL grib_release(igrib)
        CALL grib_new_from_index(idx,igrib,ierr)

        kk = kk + 1

     ENDDO 
     CALL grib_release(igrib)

     IF  (ldebug) THEN
       DO kk=k_last,k
         CALL print_grib_api_key('Duplicate:',glist(gid)%key(kk))
       ENDDO
     ENDIF


     DO i=nie_used,1,-1

        ! Create a new search
         
        IF ( csvi(i) < nies(i) ) THEN
          csvi(i) = csvi(i) + 1
          SELECT CASE(gi(i)%t)
          CASE(1)
            CALL grib_index_select(idx,cin(i),gi(i)%v(csvi(i)),ierr)
          CASE(2)
            CALL grib_index_select(idx,cin(i),gi(i)%c(csvi(i)),ierr)
          END SELECT

          DO j=i+1,nie_used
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

  IF ( glist(gid)%o_ind == 0 ) THEN
     WRITE(6,*)'Stupid programmer, o_ind not set in fill_geo'
     CALL abort
  ENDIF

  ! Clear memory
  DO i=1,nie_used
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
  NULLIFY(key,cin,tin)
  DEALLOCATE(gi,nies,csvi)

  RETURN

END SUBROUTINE fill_toc
