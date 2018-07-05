SUBROUTINE fl(infile,klun,framework)

 !
 ! Building a table of content for a FA file
 !
 ! Ulf Andrae, SMHI, 2005,2013
 !

 USE glkind, ONLY: jpim,jpib,jprb
 USE cadre,  ONLY : xundef,set_lfi_xundef
 USE typez
 USE griblist, ONLY : print_geo,glist,print_vlev,&
                      lgribprint,lmakemean,print_gribkey, &
                      allocate_gribhead,lgribinfo
 USE spectral, ONLY : do_spectral,setup_spectral,spg,nspec,&
                      espareord
 USE fa_and_grib
 USE namelist_control, ONLY : rmisval,fstart,lpgdfile
 USE lfi_header

 IMPLICIT NONE 

 ! Input
 CHARACTER(LEN=*),   INTENT(IN   ) :: infile
 CHARACTER(LEN=*),   INTENT(INOUT) :: framework
 INTEGER(KIND=jpim), INTENT(INOUT) :: klun

 ! Local

 INTEGER(KIND=jpim) :: knrec          ! number of records in LFI file

 INTEGER(KIND=jpim) ilen,ipos,iret,ii,       &
         kngrib,knbits,kstron,&
         puila,ibari,ibari2,n,j,k,l,nfound,jj

 INTEGER(KIND=8), ALLOCATABLE :: iwork(:)

 CHARACTER(LEN=16) :: cname,startrec
 CHARACTER(LEN=100) :: txt = ' '

 TYPE(geometry) :: geo
 TYPE(gribkey)  :: key
 TYPE(trans)    :: t

 REAL(KIND=jprb), ALLOCATABLE :: wrk(:)
 REAL(KIND=jprb), ALLOCATABLE :: gpwrk(:),wrk2(:)

 INTEGER(KIND=jpib),ALLOCATABLE :: zz(:)
 CHARACTER(LEN=32), ALLOCATABLE :: sfxname(:)
 CHARACTER(LEN=2),  ALLOCATABLE :: sfxtype(:)

 LOGICAL :: lexists,lspectral,issurfex

 !---------------------------------------------------------------

 !
 ! Init
 !

 issurfex = .FALSE.

 IF ( .NOT. lgribprint ) trans_printlev = 0

 !
 !      Open the file and set diagnostics
 !

 CALL openfa(klun,infile,geo,key,knrec)
 CALL allocate_gribhead(glist,knrec-7)
 glist%geo = geo

 ALLOCATE(gpwrk(geo%nlon*geo%nlat))

 CALL faitou(iret,klun,.true.,infile,'OLD',.true.,.true.,0,ibari,ibari2,TRIM(framework))
 CALL lfinim(iret,klun,0)         ! lower print level
 CALL lfimst(iret,klun,0)         ! do not print stats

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
  issurfex = .TRUE.

  CALL setup_lfi_header
 
  ALLOCATE(iwork(ilen))
  CALL lfilec(iret,klun,cname, iwork, SIZE (iwork))
  ibuf_size = iwork(1)
  DEALLOCATE(iwork)

  nfound = 0
  CHECK_LOOP : DO 

    CALL lficas(iret,klun,cname,ilen,ipos,.FALSE.) 

    SELECT CASE ( TRIM(cname))
    CASE('SFX._FBUF_DIM1')
       ALLOCATE(idim1(ibuf_size))
       CALL lfilec (iret,klun,cname,idim1,ibuf_size)
       nfound = nfound + 1
    CASE('SFX._FBUF_DIM2')
       ALLOCATE(idim2(ilen))
       CALL lfilec (iret,klun,cname,idim2,ibuf_size)
       nfound = nfound + 1
    CASE('SFX._FBUF_NAME')
       ALLOCATE(sfxname(ibuf_size))
       ALLOCATE(ibuf_name(ilen))
       CALL lfilec (iret,klun,cname,ibuf_name,SIZE(ibuf_name))
       l=1
       DO j = 1,ibuf_size
        DO k = 1,32
         sfxname(j)(k:k) = CHAR (ibuf_name(l))
         l=l+1
        ENDDO
       ENDDO
       nfound = nfound + 1

       lpgdfile = ANY(sfxname == 'DIM_NATURE' )

    CASE('SFX._FBUF_TYPE')
       ALLOCATE(sfxtype(ibuf_size))
       ALLOCATE(ibuf_type(ilen))
       CALL lfilec (iret,klun,cname,ibuf_type,SIZE(ibuf_type))
       l=1
       DO j = 1,ibuf_size
        DO k = 1,2
         sfxtype(j)(k:k) = CHAR (ibuf_type(l))
         l=l+1
        ENDDO
        IF (lgribinfo) WRITE(6,*)j,'#',sfxname(j),'|',sfxtype(j),'#',idim1(j),idim2(j)
       ENDDO
       nfound = nfound + 1

    CASE DEFAULT
       ! Skip this field for now
       CALL lficas(iret,klun,cname,ilen,ipos,.TRUE.) 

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

 ENDIF

 !
 ! Find the starting point for our search
 !
 CALL lfinfo(iret,klun,startrec,ilen,ipos)

 ii = 0
 SCAN_FILE : DO

   CALL lficas(iret,klun,cname,ilen,ipos,.FALSE.) 
   IF ( ilen == 0 ) EXIT SCAN_FILE

   IF ( cname(1:10) == 'SFX._FBUF_' ) THEN
     CALL lficas(iret,klun,cname,ilen,ipos,.TRUE.) 
     CYCLE SCAN_FILE
   ENDIF

   IF ( issurfex ) THEN

     !
     ! Check if this surfex record is a field or not
     !

     jj = -1
     DO j=1,SIZE(sfxname)
       IF ( cname(5:) == sfxname(j) ) THEN
         jj = j
         EXIT
       ENDIF
     ENDDO

     IF ( jj == -1 ) THEN
     ELSE

      SELECT CASE(sfxname(jj))
      CASE('DX','DY','XX','YY')
        ALLOCATE(zz(1))
        zz=-1_JPIB
        CALL store_conf(sfxname(jj),sfxtype(jj),1,0,zz)
        DEALLOCATE(zz)
      CASE DEFAULT
       SELECT CASE(sfxtype(jj))
       CASE('X1','X2')
         ALLOCATE(zz(1))
         zz=-1_JPIB
         CALL store_conf(sfxname(jj),sfxtype(jj),1,0,zz)
         DEALLOCATE(zz)
       CASE DEFAULT
         ALLOCATE(zz(ilen))
         CALL lfilec(iret,klun,cname,zz,ilen)
         CALL store_conf(sfxname(jj),sfxtype(jj),ilen,1,zz)
         DEALLOCATE(zz)
         CYCLE SCAN_FILE
       END SELECT
      END SELECT

     ENDIF

   ENDIF

   IF ( TRIM(cname) == 'S1D_FRAC_NATURE' ) THEN
    lpgdfile = .TRUE.
   ENDIF

   IF ( TRIM(cname) == 'S1D_FRAC_NATURE' ) THEN
    lpgdfile = .TRUE.
   ENDIF

   ii = ii + 1
   key%name = TRIM(cname)

   !
   ! Find the corresponding GRIB parameters
   !
   CALL find_fa(cname,t)

   key%ggg = t%tab
   key%ppp = t%par
   key%ttt = t%typ
   key%lll = t%lev
   key%tri = t%tri
   key%nnn = 0

   IF ( key%tri == 2 .AND. fstart(key%ppp) /= -1 ) THEN
     key%f0 = fstart(key%ppp)
   else
     key%f0 = 0
   ENDIF

   CALL fanion(iret,klun,t%cpar,t%flev,t%ctyp,lexists,lspectral, &
                kngrib,knbits,kstron,puila)


   IF ( knbits /= 0 ) THEN
     key%nobits = knbits
   ELSE
     key%nobits = 24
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

   IF (lgribprint) THEN
     txt = key%name // '>'
     CALL print_gribkey(txt,key)
   ENDIF
   glist%key(ii) = key

 ENDDO SCAN_FILE

 glist%nkey = ii

 IF (lgribprint) THEN

    WRITE(6,*)
    IF (glist%geo%nlev > 2 ) CALL print_vlev(glist%geo%nlev+1,glist%ahalf,glist%bhalf)
    WRITE(6,*)
    WRITE(6,*)'Input geometry:'
    CALL print_geo(glist%geo)

 ENDIF

 trans_printlev = 1

 ! Clean
 IF ( issurfex ) DEALLOCATE(sfxname,sfxtype)
 DEALLOCATE(gpwrk)
 IF (ALLOCATED(wrk))  DEALLOCATE(wrk)
 IF (ALLOCATED(wrk2)) DEALLOCATE(wrk2)

 RETURN

END SUBROUTINE fl
