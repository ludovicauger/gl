SUBROUTINE output_2_fa(outkey,nreadkey,outfile,lbiper,allfld, &
                       nlon,nlat,gid)
 
 !
 ! Output to FA file
 !
 ! Ulf Andrae, 2004-2005, SMHI
 !


 ! Modules

 USE glkind,           ONLY : jpib,jpim,jprb
 USE typez,            ONLY : grib_api_key,trans
 USE namelist_control, ONLY : outgeo,readkey,printlev,output_format,&
                              rmisval,letkf,outgeofile,output_type, &
                              nvgrib_nl
 USE glspectral,       ONLY : setup_spectral,gps,do_spectral,nspec,&
                              espareord,sp_oro,spg,clear_spectral
 USE grib_api_list,    ONLY : glist,lmakemean,print_grib_api_key
 USE fa_and_grib,      ONLY : find_grb
 USE lfi_header,       ONLY : lfih,idim1,idim2,ibuf_name,ibuf_type, &
                              ntiles,tiles, clear_lfi_header

 IMPLICIT NONE

 ! Input
 TYPE(grib_api_key), INTENT(INOUT) :: outkey
 INTEGER(KIND=jpim), INTENT(INOUT) :: nreadkey,nlon,nlat,gid
 CHARACTER(LEN=*),   INTENT(INOUT) :: outfile
 LOGICAL,            INTENT(IN   ) :: lbiper
 REAL(KIND=jprb),    INTENT(IN   ) :: allfld(nlon,nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim) :: j,iret,ounit,n1,n2,ilen,i,k,l,ibuf_size,imax
 INTEGER(KIND=jpim) :: INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL,INGRIG
 REAL(KIND=jprb) :: zmax,zmin
 REAL(KIND=jprb),  ALLOCATABLE :: spfld(:),spout(:),gpout(:,:)

 LOGICAL :: lmusc = .FALSE.
 LOGICAL :: llexis,llcosp
! LOGICAL,external :: fix_biper
 ! This kind should be the same as in the lfi libraries
 CHARACTER(LEN=40) :: prefix = ' ',txt
 CHARACTER(LEN=15) :: cdum

 TYPE(trans)   :: t
 TYPE(grib_api_key) :: key

 INTEGER,external :: nr_pts_active

 TYPE(grib_api_key) :: dumkey
 INTEGER(KIND=jpim) :: dumnrec,dumhrec
 INTEGER(KIND=jpim) :: outgeounit=21  

#include "fpbipere.h"
#include "etibihie.h"

 ! ----------------------------------------------------------------

 IF (printlev > 0 ) THEN
    WRITE(6,*)
    WRITE(6,*)' Start output '
    WRITE(6,*)
 ENDIF 

 IF ( TRIM(output_format) == 'MUSC_FORCING_FA' ) THEN
   outgeo%nlon   = 1
   outgeo%nlat   = 4
   outgeo%nlon_e = 0
   outgeo%nlat_e = 0
   outgeo%nlon_i = 0
   outgeo%nlat_i = 0
   outgeo%truncx = 0
   outgeo%truncy = 1
   lmusc = .TRUE.
   CALL clear_spectral
 ELSE 
   lmusc = .FALSE.
 ENDIF 

 IF ( TRIM(output_format) == 'FA' .AND. letkf ) THEN
   outgeo%nlon_e = 11
   outgeo%nlat_e = 11
   outgeo%nlon_i = 8
   outgeo%nlat_i = 8
   call glopenfa(outgeounit,trim(outgeofile),outgeo,dumkey,dumnrec,dumhrec)
 ENDIF

 ! Set truncation if not done already
 IF ( ( outgeo%truncx == 0 .OR. outgeo%truncy == 0 ) .AND. .NOT. lmusc) THEN
   outgeo%truncx = FLOOR((outgeo%nlon - 2 ) / 2._jprb )
   outgeo%truncy = FLOOR((outgeo%nlat - 2 ) / 2._jprb )
 ENDIF

 ALLOCATE(gpout(outgeo%nlon,outgeo%nlat))

 n1 = outgeo%nlon - outgeo%nlon_e
 n2 = outgeo%nlat - outgeo%nlat_e

 IF ( n1 == nlon .AND. n2 == nlat .AND. &
      outgeo%nlon_e /= 0 .AND.          &
      outgeo%nlat_e /= 0 .AND.           &
      .NOT. lbiper ) THEN
    WRITE(6,*)'E-zone will not be filled'
    CALL abort
 ENDIF

 IF ( ANY( readkey%nnn == 1 ) ) THEN

    !
    ! Biperiodice the field and do spectral transform
    !

    IF (do_spectral) CALL setup_spectral(outgeo)

    ALLOCATE(spfld(nspec),spout(nspec))
    spfld = 0._jprb

    ! If we have any spectral fields 
    ! the flag for spectral fields in FA fields should be set
    outgeo%cie = 1

 ENDIF

 !        
 ! Create a FA gridpoint/spectral file
 !


 ! Make header
 ounit = 20

 ! Find out which date to use
 !

 IF ( outkey%date /=-1 ) THEN
    ! Copy date and time information from the namelist
    key = outkey
 ELSE
    ! Find the first appropriate non ASIMOF field
    j = 1
    DO WHILE ( glist(gid)%key(j)%shortname == '254' ) 
      j = j + 1
    ENDDO
    key = glist(gid)%key(j)
 ENDIF

 ! Open an existing file
 IF ( output_type == 'APPEND' ) THEN
   WRITE(6,*)'OUTFILE:',TRIM(outfile)
   imax = 1
   CALL faitou(iret,ounit,.TRUE.,outfile,'OLD', &
               .FALSE.,.FALSE.,0,imax,imax,'ALD')
 ELSE
   CALL makefa(ounit,outfile,nreadkey,outgeo,key,gid)
 ENDIF

 IF ( lmusc .OR. lfih%nc > 0 .OR. nvgrib_nl /= -1 ) THEN
    IF ( nvgrib_nl /= -1 ) THEN
       INGRIG = nvgrib_nl
    ELSE
      INGRIG = 0
    ENDIF
      CALL faveur(iret,ounit,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
      CALL fagote(iret,ounit,INGRIG,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
 ENDIF

 DO j=1,nreadkey

    IF ( .NOT. readkey(j)%lwrite ) CYCLE
    key = readkey(j)

    IF ( ( readkey(j)%levtype == 'hybrid' .OR. & 
           readkey(j)%levtype == 'isobaricInhPa' ) &
         .AND. readkey(j)%level > outgeo%nlev ) THEN
       WRITE(6,*)'Skip:',TRIM(readkey(j)%faname)
       CYCLE
    ENDIF

    IF (readkey(j)%faname /= '#' ) THEN
       CALL split_faname(readkey(j)%faname,t)
    ELSE
       CALL find_grb(readkey(j),t,1)
          IF ( t%pid == -1 ) THEN
          CALL print_grib_api_key('No translation found for:',readkey(j))
          CALL abort
       ENDIF 
    ENDIF
    prefix = t%full_name//'< '

    IF ( lmusc ) THEN
       gpout(1:n1,1:n2) = allfld(1,1,j)
    ELSEIF ( n1 == nlon .AND. n2 == nlat ) THEN
       gpout(1:n1,1:n2) = allfld(:,:,j)
    ELSEIF ( outgeo%nlon == nlon .AND. outgeo%nlat == nlat ) THEN
       gpout = allfld(:,:,j)
    ELSE
       WRITE(6,*)'Stupid programmer'
       CALL abort
    ENDIF


    IF ( OUTPUT_TYPE == 'APPEND' ) THEN
       CALL FANION(IRET,OUNIT,TRIM(t%cpar),t%flev,TRIM(t%ctyp), &
                   LLEXIS,LLCOSP,INGRIB,INBPDG,ISTRON,IPUILA)
       CALL fagote(iret,ounit,INGRIG,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
       IF ( LLCOSP ) THEN
         readkey(j)%nnn = 1
         IF (do_spectral) CALL setup_spectral(outgeo)
         IF ( .NOT. ALLOCATED(spfld) ) THEN
           ALLOCATE(spfld(nspec),spout(nspec))
           spfld = 0._jprb
         ENDIF
       ELSE
         readkey(j)%nnn = 0
       ENDIF
    ENDIF

 
    prefix = t%full_name//'< '
    SELECT CASE (readkey(j)%nnn) 
    CASE(-1,0) 

       ! This is a gridpoint field

       IF ( lbiper ) THEN

         CALL FPBIPERE(outgeo%nlon-outgeo%nlon_e,&
                     outgeo%nlat-outgeo%nlat_e,  &
                     outgeo%nlon,outgeo%nlat,    &
                     1,outgeo%nlon*outgeo%nlat,  &
                     gpout,0,.TRUE.)

         ! The biperodization creates overshoots
         ! If the field is in the list remove negative values
         ! Theses lines will be obsolete once LNOEXTZ is default!

         IF ( fix_biper(readkey(j)%faname) ) THEN
            zmin=MINVAL(gpout(1:n1,1:n2))
            zmax=MAXVAL(gpout(1:n1,1:n2))
            WHERE(gpout < zmin ) gpout = zmin
            WHERE(gpout > zmax ) gpout = zmax
         ENDIF

       ENDIF

       ! Store logarithm of pressure
       IF ( TRIM(readkey(j)%faname) == 'SURFPRESSION' .AND. .NOT. lmusc ) gpout = LOG(gpout)

       IF ( lmakemean )  THEN
        CALL calc_fld_stat(outgeo%nlon,outgeo%nlat, &
              gpout,rmisval,.TRUE.,&
              key%fmin,key%fmen,key%fmax,key%fstd,key%nmiss)
       ENDIF

       CALL faienc(iret,ounit,TRIM(t%cpar),t%flev,TRIM(t%ctyp),    &
                   gpout,.FALSE.)

    CASE(1)

       !
       ! This is a spectral field
       !

       IF ( lbiper .AND. .NOT. lmusc )        &
       CALL ETIBIHIE(outgeo%nlon,outgeo%nlat, &
            1,outgeo%nlon-outgeo%nlon_e,      &
            outgeo%nlat-outgeo%nlat_e,1,      &
            outgeo%nlon,gpout,                &
            .TRUE.,.TRUE.,0)

       ! Store logarithm of pressure
       IF ( TRIM(readkey(j)%faname) == 'SURFPRESSION') gpout = LOG(gpout)

       IF ( lmakemean )  THEN
        CALL calc_fld_stat(outgeo%nlon,outgeo%nlat, &
              gpout,rmisval,.TRUE., &
              key%fmin,key%fmen,key%fmax,key%fstd,key%nmiss)
       ENDIF

       CALL gps(spfld,nspec,gpout,outgeo%nlon,outgeo%nlat)
       IF (printlev > 1 ) CALL print_grib_api_key('Transform:',readkey(j))

       CALL espareord(1,nspec,spout,spfld,.FALSE.)     

       IF ( readkey(j)%faname == 'SPECSURFGEOPOTEN' .AND. ALLOCATED(sp_oro)) THEN
          WRITE(6,*)'Write spectral oro from climate file'
          CALL faienc(iret,ounit,'SPECSURF',0,'GEOPOTEN',sp_oro,.TRUE.)
          DEALLOCATE(sp_oro) 
       ELSE
          CALL faienc(iret,ounit,TRIM(t%cpar),t%flev,TRIM(t%ctyp),    &
                      spout,.TRUE.)
       ENDIF

    END SELECT

    IF (printlev > 0 ) THEN
      txt = 'WRITE '//key%faname//'>'
      CALL print_grib_api_key(txt,key)
    ENDIF

 ENDDO

 IF ( lfih%nc > 0 ) THEN

  !
  ! Write surfex information if available
  !

  IF ( lmusc ) THEN

   !
   ! Modify the number of points information
   !
   CALL get_lfih_ind('DIM_FULL',i)
   lfih%conf(i)%val=outgeo%nlon*outgeo%nlat
   CALL get_lfih_ind('IMAX',i)
   lfih%conf(i)%val=outgeo%nlon
   CALL get_lfih_ind('JMAX',i)
   lfih%conf(i)%val=outgeo%nlat

   DO j=1,ntiles
    cdum = 'DIM_'//TRIM(tiles(j))
    CALL get_lfih_ind(cdum,i)
    IF ( i > 0 ) THEN
     cdum = 'FRAC_'//TRIM(tiles(j))
     lfih%conf(i)%val = &
     nr_pts_active(cdum,1,1,nreadkey,allfld,-1.0_jprb) * outgeo%nlat
    ENDIF
   ENDDO

  ENDIF

  DO i=1,lfih%nc

   ! 
   ! Write the non data fields
   ! 

   IF ( lfih%conf(i)%com == 'X1') CYCLE

   ilen  = SIZE(lfih%conf(i)%val)
   IF ( ilen == 0 ) CYCLE
   prefix ='SFX.'//TRIM(lfih%conf(i)%txt)
   CALL lfiecr(iret,ounit,TRIM(prefix),lfih%conf(i)%val,ilen)

  ENDDO

  IF( ALLOCATED(idim1) ) &
  DEALLOCATE(idim1,idim2,ibuf_name,ibuf_type)
  ibuf_size=lfih%nc

  ALLOCATE(idim1(ibuf_size), &
           idim2(ibuf_size), &
           ibuf_name(32*ibuf_size), &
           ibuf_type(2*ibuf_size))

  ! Set the type and first dimension
  l=1
  idim1 = -1 
  DO j = 1,lfih%nc
   DO k = 1,2
     ibuf_type(l)=ICHAR(lfih%conf(j)%com(k:k))
     l=l+1
   ENDDO
   SELECT CASE(lfih%conf(j)%com)
    CASE('L1')
     idim1(j) = SIZE(lfih%conf(j)%val)
    CASE('X1')
     idim1(j) = outgeo%nlon*outgeo%nlat
    CASE('X2')
     idim1(j) = outgeo%nlon*outgeo%nlat
   END SELECT
  ENDDO

  ! Set the second dimension properly
  idim2 = 0
  DO j=1,nreadkey
    IF ( .NOT. readkey(j)%lwrite ) CYCLE
    CALL get_lfih_ind(readkey(j)%faname(5:),i)
    IF ( i > 0 ) THEN
      IF ( lfih%conf(i)%com == 'X2' ) &
      idim2(i) = idim2(i) + 1
    ENDIF 
  ENDDO
  WHERE( idim2 == 0 ) idim2 = -1

  ! Set the names
  l=1
  DO j = 1,lfih%nc
   DO k = 1,32
     ibuf_name(l)=ICHAR(lfih%conf(j)%txt(k:k))
     l=l+1
   ENDDO
  ENDDO

  CALL lfiecr(iret,ounit,'SFX._FBUF_SIZE',ibuf_size,1)
  CALL lfiecr(iret,ounit,'SFX._FBUF_DIM1',idim1,SIZE(idim1))
  CALL lfiecr(iret,ounit,'SFX._FBUF_DIM2',idim2,SIZE(idim2))
  CALL lfiecr(iret,ounit,'SFX._FBUF_NAME',ibuf_name,SIZE(ibuf_name))
  CALL lfiecr(iret,ounit,'SFX._FBUF_TYPE',ibuf_type,SIZE(ibuf_type))

  CALL clear_lfi_header

 ENDIF


 IF ( output_type == 'APPEND' ) THEN
   CALL fairme(iret,ounit,'KEEP')
 ELSE
   ! Close the fa file
   CALL lfifer(iret,ounit,'keep')
 ENDIF


 ! Clear memory
 DEALLOCATE(gpout)
 IF(ALLOCATED(spfld)) DEALLOCATE(spfld,spout)

 RETURN

CONTAINS
!-------------------------------------------
LOGICAL FUNCTION fix_biper(faname)

 !
 ! Fields that should be "fixed" after biperodization
 !

 IMPLICIT NONE

 CHARACTER(LEN=*) :: faname

 CHARACTER(LEN=16) :: fix_list(35)
 
 fix_list = (/        &
  'SURFZ0.FOIS.G   ', &
  'SURFALBEDO      ', &
  'SURFEMISSIVITE  ', &
  'SURFEPAIS.SOL   ', &
  'SURFVAR.GEOP.ANI', &
  'SURFVAR.GEOP.DIR', &
  'SURFET.GEOPOTENT', &
  'SURFIND.TERREMER', &
  'SURFPROP.VEGETAT', &
  'SURFIND.VEG.DOMI', &
  'SURFIND.FOLIAIRE', &
  'SURFPROP.ARGILE ', &
  'SURFPROP.SABLE  ', &
  'SURFRESI.STO.MIN', &
  'SURFGZ0.THERM   ', &
  'SURFALBEDO.SOLNU', &
  'SURFALBEDO.VEG  ', &
  'SURFAEROS.SEA   ', &
  'SURFAEROS.LAND  ', &
  'SURFAEROS.SOOT  ', &
  'SURFAEROS.DESERT', &
  'SURFA.OF.OZONE  ', &
  'SURFB.OF.OZONE  ', &
  'SURFC.OF.OZONE  ', &
  'SURFTEMPERATURE ', &
  'SURFRESERV.EAU  ', &
  'PROFTEMPERATURE ', &
  'PROFRESERV.EAU  ', &
  'SURFRESERV.INTER', &
  'SURFRESERV.NEIGE', &
  'SURFALBEDO NEIGE', &
  'SURFDENSIT.NEIGE', &
  'SURFRESERV.GLACE', &
  'PROFRESERV.GLACE', &
  'SURFRES.EVAPOTRA'/)

  fix_biper = ANY(fix_list == faname )

END FUNCTION fix_biper

END SUBROUTINE output_2_fa
