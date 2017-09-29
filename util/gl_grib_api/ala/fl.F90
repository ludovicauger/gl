SUBROUTINE fl(fid)

 !
 ! Building a table of content for a FA file
 !
 ! Ulf Andrae, SMHI, 2005,2013
 !

 USE glkind, ONLY: jpim,jprb
 USE cadre,  ONLY : xundef,set_lfi_xundef,issurfex
 USE typez
 USE konstants
 USE grib_api_list, ONLY : glist,lgribprint,lmakemean,lgribinfo
 USE spectral, ONLY : do_spectral,setup_spectral,spg,nspec,&
                      espareord
 USE fa_and_grib
 USE namelist_control, ONLY : rmisval,skipsurfex,fstart,lpgdfile
 USE grib_api

 IMPLICIT NONE 

 ! Input
 INTEGER(KIND=jpim), INTENT(IN) :: fid

 ! Local

 INTEGER(KIND=jpim) ilen,ipos,iret,ii, &
         kngrib,knbits,kstron, &
         puila,ibari,ibari2,knrec, &
         gid,n,j,k,l,nfound,jj,hnrec

 INTEGER(KIND=8), ALLOCATABLE :: iwork(:)

 INTEGER,        POINTER :: klun

 CHARACTER(LEN=16) :: cname,startrec,cdum
 CHARACTER(LEN=100) :: txt = ' '

 TYPE(geometry), POINTER :: geo
 TYPE(grib_api_key)  :: key
 TYPE(trans)         :: t

 REAL(KIND=jprb), ALLOCATABLE :: wrk(:)
 REAL(KIND=jprb), ALLOCATABLE :: gpwrk(:),wrk2(:)

 INTEGER(KIND=8),   ALLOCATABLE :: idim1(:),idim2(:)
 CHARACTER(LEN=32), ALLOCATABLE :: sfxname(:)
 CHARACTER(LEN=2),  ALLOCATABLE :: sfxtype(:)

 LOGICAL :: lexists,lspectral,lskip,has_surfex_info

 !---------------------------------------------------------------
 klun => glist(fid)%unit
 geo  => glist(fid)%geo
 CALL init_grib_api_key(1,key)
 CALL init_geo(geo)

 ! Clone a GRIB1 message from a suitable example
 CALL grib_new_from_samples(gid,'GRIB1')
 CALL grib_set(gid,'centre',geo%center)

 has_surfex_info = .FALSE.

 IF ( .NOT. lgribprint ) trans_printlev = 0

 !
 !      Open LFI file and set diagnostics
 !

 CALL openfa(klun,glist(fid)%fname,geo,key,knrec,hnrec)
 CALL get_cadre_vlev(fid)

 ALLOCATE(gpwrk(geo%nlon*geo%nlat))

 CALL faitou(iret,klun,.TRUE.,glist(fid)%fname,'OLD',.TRUE.,.TRUE.,0,ibari,ibari2,glist(fid)%framework)
 CALL lfinim(iret,klun,0)         ! lower print level
 CALL lfimst(iret,klun,0)         ! do not print stats

 IF (glist(fid)%allocated) DEALLOCATE(glist(fid)%key)
 ALLOCATE(glist(fid)%key(knrec-hnrec))
 
 CALL lficas(iret,klun,startrec,ilen,ipos,.TRUE.) 
 CALL lficap(iret,klun,startrec,ilen,ipos,.FALSE.) 

 !
 ! Check if we have any special surfex records
 !
 !
 cname = 'SFX._FBUF_SIZE'
 CALL lfinfo(iret,klun,cname,ilen,ipos)

 IF ( ilen > 0 ) THEN

  !
  ! Get the surfex descriptors and their type
  !
  has_surfex_info = .TRUE.
  issurfex = .TRUE.
  lignore_shortname = issurfex
 
  IF ( lgribinfo ) WRITE(6,*)'This file contains surfex information'
 
  ALLOCATE(iwork(1))
  CALL lfilec(iret,klun,cname, iwork, SIZE (iwork))
  n = iwork(1)
  DEALLOCATE(iwork)

  nfound = 0
  CHECK_LOOP : DO 

    CALL lficas(iret,klun,cname,ilen,ipos,.FALSE.) 

    SELECT CASE ( TRIM(cname))
    CASE('SFX._FBUF_DIM1')
       ALLOCATE(idim1(n))
       CALL lfilec (iret,klun,cname,idim1,n)
       nfound = nfound + 1
    CASE('SFX._FBUF_DIM2')
       ALLOCATE(idim2(n))
       CALL lfilec (iret,klun,cname,idim2,n)
       nfound = nfound + 1
    CASE('SFX._FBUF_NAME')
       ALLOCATE(sfxname(n))
       ALLOCATE(iwork(n*32))
       CALL lfilec (iret,klun,cname,iwork,SIZE(iwork))
       l=1
       DO j = 1,n
        DO k = 1,32
         sfxname(j)(k:k) = CHAR (iwork(l))
         l=l+1
        ENDDO
       ENDDO
       DEALLOCATE(iwork)
       nfound = nfound + 1

       lpgdfile = ANY(sfxname == 'DIM_NATURE' )

    CASE('SFX._FBUF_TYPE')
       ALLOCATE(sfxtype(n))
       ALLOCATE(iwork(n*2))
       CALL lfilec (iret,klun,cname,iwork,SIZE(iwork))
       l=1
       DO j = 1,n
        DO k = 1,2
         sfxtype(j)(k:k) = CHAR (iwork(l))
         l=l+1
        ENDDO

        IF ( lgribinfo  ) &
        WRITE(6,*)sfxname(j),sfxtype(j)

       ENDDO
       DEALLOCATE(iwork)
       nfound = nfound + 1

    CASE DEFAULT
       ! Read and ignore any other field
       ALLOCATE(iwork(ilen))
       CALL lfilec (iret,klun,cname,iwork,SIZE(iwork))
       DEALLOCATE(iwork)
    END SELECT

    IF ( nfound == 4 ) EXIT

  ENDDO CHECK_LOOP


  !
  ! Determine the surfex version and set 
  ! missing value indicator accordingly
  !

  cname = 'SFX.VERSION'
  CALL lfinfo(iret,klun,cname,ilen,ipos)
  ALLOCATE(iwork(ilen))
  CALL lfilec (iret,klun,cname, iwork,ilen)
  n = iwork(1)
  CALL set_lfi_xundef(n)
  DEALLOCATE(iwork)
  rmisval = xundef
  WRITE(6,*)'Set missing value to',rmisval

 ENDIF

 ii = 0

 !
 ! Find the starting point for our search
 !
 CALL lfinfo(iret,klun,startrec,ilen,ipos)

 key%gv = 1

 SCAN_FILE : DO

   lskip = .FALSE.
   CALL lficas(iret,klun,cname,ilen,ipos,.FALSE.) 
   IF ( ilen == 0 ) EXIT SCAN_FILE

   IF ( has_surfex_info ) THEN

     !
     ! Check if this surfex record is a field or not
     !
     cdum = ''

     jj = -1
     DO j=1,SIZE(sfxname)
       IF ( cname(5:) == sfxname(j) ) THEN
         jj = j
         cdum = sfxtype(j)
         EXIT
       ENDIF
     ENDDO

     IF ( jj == -1 ) THEN
       IF ( cname(1:10) == 'SFX._FBUF_' ) THEN
         lskip = .TRUE.
       ELSE
         lskip = .FALSE.
       ENDIF
     ELSE
       lskip = ( ( .NOT. ( sfxtype(jj)(1:2) == 'X1' .OR. &
                           sfxtype(jj)(1:2) == 'X2' ) .OR. &
                 ( sfxname(j) == 'XX' .OR. &
                   sfxname(j) == 'YY' .OR. &
                   sfxname(j) == 'DX' .OR. &
                   sfxname(j) == 'DY' )) )
     ENDIF

   ENDIF

   IF ( .NOT. lskip .AND. skipsurfex ) THEN
     !
     ! Skip the surfex fields if asked for
     !
     lskip = ( cname(1:4) == 'SFX.' .OR. & 
               cname(1:4) == 'X001' .OR. & 
               cname(1:4) == 'X002' )
   ENDIF

   IF ( lskip ) THEN
     IF ( lgribinfo ) WRITE(6,*)'Skip:',cname,' ',cdum
     CALL lficas(iret,klun,cname,ilen,ipos,.TRUE.) 
     CYCLE SCAN_FILE
   ENDIF

   IF ( TRIM(cname) == 'S1D_FRAC_NATURE' ) THEN
    lpgdfile = .TRUE.
   ENDIF

   ii = ii + 1
   key%faname = TRIM(cname)

   !
   ! Find the corresponding GRIB parameters
   !
   CALL find_fa(cname,t)

   IF ( t%t2v > 0 ) THEN
     key%t2v     = t%t2v
     key%pid     = t%pid
     key%levtype = t%levtype
     key%level   = t%level
     key%tri     = t%tri
     key%nnn     = 0
   ELSE
     key%pid       = -1
     key%shortname = '#'
     key%t2v       = 0
   ENDIF

   IF ( key%tri == 2 .AND. fstart(key%pid) /= -1 ) THEN
     key%startstep = fstart(key%pid)
   else
     key%startstep = 0
   ENDIF

   CALL fanion(iret,klun,t%cpar,t%flev,t%ctyp,lexists,lspectral, &
                kngrib,knbits,kstron,puila)


   IF ( knbits /= 0 ) THEN
     key%nbit = knbits
   ELSE
     key%nbit = 24
   ENDIF

   IF( lspectral ) key%nnn = 1

   IF (lmakemean) THEN
     IF (lspectral .AND. lexists) THEN

          IF ( do_spectral ) CALL setup_spectral(geo)
          IF (.NOT.ALLOCATED(wrk))  ALLOCATE(wrk(nspec))
          IF (.NOT.ALLOCATED(wrk2)) ALLOCATE(wrk2(nspec))

          CALL facile(iret,klun,t%cpar,t%flev,t%ctyp,wrk,lspectral)
          CALL espareord(1,nspec,wrk,wrk2,.TRUE.)
          CALL spg(wrk2,nspec,gpwrk,geo%nlon,geo%nlat)
       ELSE
          CALL facile(iret,klun,t%cpar,t%flev,t%ctyp,gpwrk,lspectral)
       ENDIF

       CALL calc_fld_stat(geo%nlon,geo%nlat,gpwrk,rmisval, &
                          key%fmin,key%fmen,key%fmax,key%fstd,.TRUE.)
    ENDIF

    ! Get the corresponding shortname
    IF ( .NOT. has_surfex_info .AND. .NOT. lignore_shortname ) CALL get_shortname(gid,key)

    IF (lgribprint) THEN
       txt = key%faname // '>'
       CALL print_grib_api_key(txt,key)
    ENDIF
    glist(fid)%key(ii) = key

 ENDDO SCAN_FILE

 glist(fid)%nkey = ii

 IF (lgribprint) THEN

    WRITE(6,*)
    IF (glist(fid)%geo%nlev > 2 ) CALL print_vlev(geo%nlev+1,glist(fid)%ahalf,glist(fid)%bhalf)
    WRITE(6,*)
    WRITE(6,*)'Input geometry:'
    CALL print_geo(geo)

 ENDIF

 trans_printlev = 1
 CALL grib_release(gid)

 ! Clean
 IF ( has_surfex_info ) DEALLOCATE(sfxname,sfxtype,idim1,idim2)
 DEALLOCATE(gpwrk)
 IF (ALLOCATED(wrk))  DEALLOCATE(wrk)
 IF (ALLOCATED(wrk2)) DEALLOCATE(wrk2)

 RETURN

END SUBROUTINE fl
