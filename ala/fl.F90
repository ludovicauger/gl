SUBROUTINE fl(fid)

 !
 ! Building a table of content for a FA file
 !
 ! Ulf Andrae, SMHI, 2005-2018
 !

 USE glkind,           ONLY : jpim,jpib,jprb,jprm
 USE cadre,            ONLY : xundef,set_lfi_xundef,issurfex
 USE typez,            ONLY : geometry, grib_api_key, trans, init_geo
 USE grib_api_list,    ONLY : glist,lgribprint,lmakemean,lgribinfo, &
                              init_grib_api_key,print_grib_api_key
 USE glspectral,       ONLY : do_spectral,setup_spectral,spg,nspec,&
                              espareord
 USE fa_and_grib,      ONLY : find_fa, trans_printlev
 USE namelist_control, ONLY : rmisval,skipsurfex,fstart, &
                              lignore_shortname,lpgdfile, tosp_names, tosp_start, &
                              printlev
 USE lfi_header,       ONLY : ibuf_name, ibuf_type, idim1, idim2, &
                              setup_lfi_header
 USE grib_api, ONLY : grib_new_from_samples, grib_set, grib_release

 IMPLICIT NONE 

 ! Input
 INTEGER(KIND=jpim), INTENT(IN) :: fid

 ! Local

 INTEGER(KIND=jpim) ilen,ipos,iret,ii, &
         kngrib,knbits,kstron, &
         puila,ibari,ibari2,knrec, &
         gid,n,j,k,l,nfound,jj,hnrec, &
         ibuf_size,fnpoints,isfxpatch,stat

 INTEGER(KIND=8), ALLOCATABLE :: iwork(:)

 INTEGER,        POINTER :: klun

 CHARACTER(LEN=2) :: cid
 CHARACTER(LEN=16) :: fname,cname,startrec,startrec_fbuf,cnprev
 CHARACTER(LEN=100) :: txt = ' '

 TYPE(geometry), POINTER :: geo
 TYPE(grib_api_key)  :: key
 TYPE(trans)         :: t

 REAL(KIND=jprb)              :: fmisval
 REAL(KIND=jprb)              :: fmaxdiff
 REAL(KIND=jprb), ALLOCATABLE :: wrk(:)
 REAL(KIND=jprb), ALLOCATABLE :: gpwrk(:),wrk2(:)

 INTEGER(KIND=jpib),ALLOCATABLE :: zz(:)
 CHARACTER(LEN=32), ALLOCATABLE :: sfxname(:)
 CHARACTER(LEN=2),  ALLOCATABLE :: sfxtype(:)

 LOGICAL :: lexists,lspectral,has_surfex_info
 LOGICAL :: lsurfex_found,lsurfex_file

 !---------------------------------------------------------------
 klun => glist(fid)%unit
 geo  => glist(fid)%geo
 CALL init_grib_api_key(key)
 CALL init_geo(geo)

 ! Clone a GRIB1 message from a suitable example
 CALL grib_new_from_samples(gid,'GRIB1')
 CALL grib_set(gid,'centre',geo%center)

 has_surfex_info = .FALSE.
 lsurfex_found = .FALSE.
 lsurfex_file  = .FALSE.

 IF ( .NOT. lgribprint ) trans_printlev = 0

 !
 !      Open LFI file and set diagnostics
 !

 CALL glopenfa(klun,glist(fid)%fname,geo,key,knrec,hnrec)
 CALL get_cadre_vlev(fid)

 ALLOCATE(gpwrk(geo%nlon*geo%nlat))

 WRITE(cid,'(I2.2)')klun
 glist(fid)%framework='GL_'//cid
 CALL faitou(iret,klun,.TRUE.,glist(fid)%fname,'OLD',.TRUE.,.TRUE.,0,ibari,ibari2,glist(fid)%framework)
 CALL lfinim(iret,klun,0)         ! lower print level
 CALL lfimst(iret,klun,.false.)   ! do not print stats

 IF (glist(fid)%allocated) DEALLOCATE(glist(fid)%key)
 ALLOCATE(glist(fid)%key(knrec-hnrec))

 ! Start from the beginning again
 startrec='CADRE-DIMENSIONS'
 CALL lfinfo(iret,klun,startrec,ilen,ipos)

 !
 ! Check if we have any special surfex records
 !
 !

 has_surfex_info = .FALSE.
 startrec_fbuf=startrec
 SURFEX_SEARCH : DO

   cnprev = startrec_fbuf
   CALL lficas(iret,klun,startrec_fbuf,ilen,ipos,.TRUE.) 
   IF ( ilen == 0 ) EXIT SURFEX_SEARCH
   fname = startrec_fbuf(1:)
   READ ( fname(2:4),*,iostat = stat)isfxpatch
   IF ( stat /= 0 ) isfxpatch = 999
   IF ( printlev > 1 ) WRITE(6,*)'Checking  SURFEX file    : ',fname,issurfex,lsurfex_file,fmisval
   IF ( (fname(1:4)  == 'SFX.' .OR.  &
        (fname(1:2)  == 'X0' .AND.   &
         isfxpatch   <= 12        )) &
          .AND. issurfex             &
          .AND. .NOT. lsurfex_file ) THEN
     fmisval = xundef
     IF ( printlev > 0 ) WRITE(6,*)'Detected SURFEX file, setting fmisval = ',fmisval
     lsurfex_file = .TRUE.
     cname = fname(1:)
   ENDIF
   IF ( fname(1:10) == 'SFX._FBUF_' ) THEN
     !!OV seems broken in cy49?? CALL lficap(iret,klun,startrec_fbuf,ilen,ipos,.FALSE.)
     startrec_fbuf = cnprev
     has_surfex_info = .TRUE.
     cname = fname(1:)
     EXIT SURFEX_SEARCH
   ENDIF

 ENDDO SURFEX_SEARCH

 IF ( has_surfex_info ) THEN
  IF ( printlev > 0 ) WRITE(6,*)'Process  SURFEX metadata: ',cname

  cname = 'SFX._FBUF_SIZE'
  CALL lfinfo(iret,klun,cname,ilen,ipos)

  !
  ! Get the surfex descriptors and their type
  !
  has_surfex_info = .TRUE.
  issurfex = .TRUE.

  CALL setup_lfi_header

  lignore_shortname = issurfex
 
  IF ( lgribinfo ) WRITE(6,*)'This file contains surfex information'

  ALLOCATE(iwork(ilen))
  CALL lfilec(iret,klun,cname, iwork, SIZE (iwork))
  ibuf_size = iwork(1)
  DEALLOCATE(iwork)

  nfound = 0
  ii = 0
  CALL lfinfo(iret,klun,startrec_fbuf,ilen,ipos)

  CHECK_LOOP : DO 

    CALL lficas(iret,klun,cname,ilen,ipos,.FALSE.) 
    ii = ii + 1

    SELECT CASE (TRIM(cname))
    CASE('SFX._FBUF_DIM1')
       IF ( ALLOCATED(idim1)) DEALLOCATE(idim1)
       ALLOCATE(idim1(ibuf_size))
       CALL lfilec (iret,klun,cname,idim1,ibuf_size)
       nfound = nfound + 1
    CASE('SFX._FBUF_DIM2')
       IF ( ALLOCATED(idim2)) DEALLOCATE(idim2)
       ALLOCATE(idim2(ilen))
       CALL lfilec (iret,klun,cname,idim2,ibuf_size)
       nfound = nfound + 1
    CASE('SFX._FBUF_NAME')
       ALLOCATE(sfxname(ibuf_size))
       IF ( ALLOCATED(ibuf_name)) DEALLOCATE(ibuf_name)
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
       IF ( ALLOCATED(ibuf_type)) DEALLOCATE(ibuf_type)
       ALLOCATE(ibuf_type(ilen))
       CALL lfilec (iret,klun,cname,ibuf_type,SIZE(ibuf_type))
       l=1
       DO j = 1,ibuf_size
        DO k = 1,2
         sfxtype(j)(k:k) = CHAR (ibuf_type(l))
         l=l+1
        ENDDO
       ENDDO
       nfound = nfound + 1

    CASE DEFAULT
       ! Skip this field for now
       CALL lficas(iret,klun,cname,ilen,ipos,.TRUE.) 

    END SELECT

    IF ( nfound == 4 ) EXIT
    IF (iret /=0 .or. ipos == 0 .or. ii > ibuf_size) then
       WRITE(6,*) 'fl: CHECK_LOOP failed, nfound,iret,ipos,ii =', nfound,iret,ipos,ii
       CALL abort
    ENDIF

  ENDDO CHECK_LOOP

  IF ( lgribinfo ) THEN
   DO j = 1,ibuf_size
    WRITE(6,'(I4.4,5A,2I8)')j,' ',sfxname(j),'|',sfxtype(j),' ',idim1(j),idim2(j)
   ENDDO
  ENDIF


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
  fmisval = xundef
  IF (lgribinfo .OR. printlev > 1) WRITE(6,*)'Set SURFEX missing value to',fmisval

 ELSEIF ( .NOT. has_surfex_info .AND. .NOT. lsurfex_file ) THEN
  issurfex=.FALSE.
  fmisval = rmisval
  IF ( printlev > 1 ) WRITE(6,*)'Found non-SURFEX file    : ',fname,issurfex,lsurfex_file,fmisval
 ENDIF

 !
 ! Find the starting point for our search
 !
 startrec='CADRE-DIMENSIONS'
 CALL lfinfo(iret,klun,startrec,ilen,ipos)

 key%gv = 1
 ii = 0
 SCAN_FILE : DO

   CALL lficas(iret,klun,cname,ilen,ipos,.FALSE.) 
   IF ( ilen == 0 ) EXIT SCAN_FILE

   IF ( cname(1:10) == 'SFX._FBUF_' .OR. skip_me(cname) ) THEN
     CALL lficas(iret,klun,cname,ilen,ipos,.TRUE.) 
     CYCLE SCAN_FILE
   ENDIF

   IF ( has_surfex_info ) THEN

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

   ii = ii + 1
   key%faname = TRIM(cname)
   key%uvrelativetogrid=-1
   CALL is_this_a_vector_field(key)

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
     key%levtype   = '#'
     key%level     = 0
     key%t2v       = 0
   ENDIF

   key%startstep = startstep(cname,key%pid,key%tri)

   CALL fanion(iret,klun,t%cpar,t%flev,t%ctyp,lexists,lspectral, &
               kngrib,knbits,kstron,puila)

   IF ( knbits /= 0 ) THEN
     key%nbit = knbits
   ELSE
     key%nbit = 24
   ENDIF

   IF( lspectral ) key%nnn = 1

   IF (lmakemean .OR. &
           ((issurfex .OR. lsurfex_file) .AND. .NOT. lsurfex_found) ) THEN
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

       ! Identify a single precision SURFEX file and set xundef appropriately
       IF ((issurfex .OR. lsurfex_file) .AND. .NOT. lsurfex_found) THEN
          CALL calc_fld_stat(geo%nlon,geo%nlat,gpwrk,xundef,.TRUE., &
                  key%fmin,key%fmen,key%fmax,key%fstd,key%nmiss)
          fmaxdiff = ABS(xundef-key%fmax)
          fnpoints = geo%nlon*geo%nlat
          IF ( printlev > 1 ) THEN
            WRITE(6,*)'SURFEX: Checking FANAME and xundef (d,s): ', key%faname,xundef,REAL(xundef,jprm)
            WRITE(6,*)'fmin,fmax,nmiss DP: ',key%fmin,key%fmax, key%nmiss
            WRITE(6,*)'Comparing key%fmax and xundef (DP): ', key%fmax,xundef
            WRITE(6,*)'Result    xundef  -  key%fmax: ', fmaxdiff
          ENDIF
          IF ( key%nmiss == fnpoints ) THEN
            IF ( printlev > 0 ) WRITE(6,*)'SURFEX: Empty field, size, missing: ', fnpoints, key%nmiss
          ELSE
            IF ( fmaxdiff < 1.e+13_jprb ) THEN
              xundef = REAL(xundef,jprm)
              CALL calc_fld_stat(geo%nlon,geo%nlat,gpwrk,xundef,.TRUE., &
                      key%fmin,key%fmen,key%fmax,key%fstd,key%nmiss)
              IF ( printlev > 1 ) THEN
                WRITE(6,*)'SURFEX: Checking FANAME and xundef (SP): ', key%faname,xundef
                WRITE(6,*)'fmin,fmax,nmiss SP: ',key%fmin, key%fmax, key%nmiss
              ENDIF
              IF ( key%nmiss == fnpoints ) THEN
                IF ( printlev > 0 ) WRITE(6,*)'SURFEX: Empty field, size, missing: ', fnpoints, key%nmiss
              ELSE
                lsurfex_found = .TRUE.
                fmisval = xundef
                IF ( printlev > 0 ) WRITE(6,*)'Setting xundef for single precision SURFEX:',fmisval
              ENDIF
            ELSEIF ( key%nmiss > 0 ) THEN
              IF ( printlev > 0 ) WRITE(6,*)'Found valid SURFEX precision:',fmisval
              lsurfex_found = .TRUE.
            ENDIF
          ENDIF
       ENDIF

     IF (lmakemean ) &
       CALL calc_fld_stat(geo%nlon,geo%nlat,gpwrk,fmisval,.TRUE., &
               key%fmin,key%fmen,key%fmax,key%fstd,key%nmiss)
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
 IF ( ALLOCATED(sfxname)) DEALLOCATE(sfxname)
 IF ( ALLOCATED(sfxtype)) DEALLOCATE(sfxtype)
 DEALLOCATE(gpwrk)
 IF (ALLOCATED(wrk))  DEALLOCATE(wrk)
 IF (ALLOCATED(wrk2)) DEALLOCATE(wrk2)

 RETURN

 CONTAINS

 ! ----------------------------------------------------------------------------
 ! ----------------------------------------------------------------------------
 ! ----------------------------------------------------------------------------

 INTEGER FUNCTION startstep(cname,pid,tri)

   IMPLICIT NONE
   CHARACTER(LEN=*), INTENT(IN) :: cname
   INTEGER(KIND=JPIM), INTENT(IN) :: pid,tri

   INTEGER(KIND=JPIM) :: i

   i=1
   startstep = 0
   DO WHILE ( tosp_names(i) /= '#' )
     IF ( TRIM(tosp_names(i)) == TRIM(cname) ) THEN
       startstep=tosp_start
       EXIT
     ENDIF
     i=i+1
   ENDDO
   IF ( startstep == 0 ) THEN
     IF ( tri == 2 .AND. fstart(pid) /= -1 ) THEN
       startstep = fstart(pid)
       ENDIF
   ENDIF

 END FUNCTION startstep


 ! ----------------------------------------------------------------------------
 ! ----------------------------------------------------------------------------
 ! ----------------------------------------------------------------------------

 LOGICAL FUNCTION skip_me(cname)

   IMPLICIT NONE
   CHARACTER(LEN=*), INTENT(IN) :: cname

   SELECT CASE(TRIM(cname))
     CASE('CADRE')
      skip_me = .TRUE.
     CASE('SURFEX')
      skip_me = .TRUE.
     CASE('header')
      skip_me = .TRUE.
     CASE('CADRE-DIMENSIONS')
      skip_me = .TRUE.
     CASE('CADRE-FRANKSCHMI')
      skip_me = .TRUE.
     CASE('CADRE-REDPOINPOL')
      skip_me = .TRUE.
     CASE('CADRE-SINLATITUD')
      skip_me = .TRUE.
     CASE('CADRE-FOCOHYBRID')
      skip_me = .TRUE.
     CASE('ALD','CADRE.STANDARD.E','CADRE.CLIM','FULLPOS','Const.Clim.Surfa','FA_SP2GP')
      skip_me = .TRUE.
     CASE('ARP')
      skip_me = .TRUE.
     CASE('DATX-DES-DONNEES')
      skip_me = .TRUE.
     CASE('DATE-DES-DONNEES')
      skip_me = .TRUE.
     CASE DEFAULT
      skip_me = .FALSE.
   END SELECT

   END FUNCTION skip_me

END SUBROUTINE fl
