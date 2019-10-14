<<<<<<< HEAD
program addpearp

! Purpose
! -------
! Create PEARO initial perturbations by adding to the Arome analysis PEARP 
! perturbations

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMLUN  , ONLY : NULOUT

  implicit none
  ! --------------------------
  integer(KIND=JPIM),parameter :: iref=71   ! logical unit of ref state
  integer(KIND=JPIM),parameter :: maxmb=100       ! max allowed ensemble size on input or output
  integer(KIND=JPIM),parameter :: iverb=2      !   verbosity level
  integer(KIND=JPIM),parameter :: NVAR=16
  integer(KIND=JPIM),parameter :: NVARPERT=5
  integer(KIND=JPIM),parameter :: NVCLIM=8
  integer(KIND=JPIM), parameter :: nbig=2500000       ! max number of spectral/grid values
  integer(KIND=JPIM),allocatable :: ifeda(:)  !      units of input EDAs
  integer(KIND=JPIM),allocatable :: ifae(:)  !      units of input AEARO
  integer(KIND=JPIM),allocatable :: ifens(:)  !              of output ensemble ICs
  integer(KIND=JPIM) :: iret,ierr,idummy,jj,jk,jlev,icnt,jvar
  integer(KIND=JPIM) :: NBPERT
  integer(KIND=JPIM),dimension(4) :: NBLEV           ! level modulation function
  real(KIND=JPRB),allocatable :: zref(:),zeda(:,:),zae(:,:),zens(:),zavg(:),zavgae(:)
  real(KIND=JPRB) :: zscale,zscaleae,zz,zzae,zpearp,zaearo
  character(len=200) :: cfref,cfeda,cfens,cfae
  character(len=3) :: cmb
  character(len=3) :: clev
  character(len=16) :: clevtype
  character(len=16),DIMENSION(NVAR) :: CVAR= &
                           &(/'TEMPERATURE     '&
                            &,'WIND.U.PHYS     '&
                            &,'WIND.V.PHYS     '&
                            &,'SURFPRESSION    '&
                            &,'HUMI.SPECIFI    '&
                            &,'SURFGEOPOTEN    '&
                            &,'SURFTEMPERATURE '&
                            &,'SURFRESERV.NEIGE'&
                            &,'PRESS.DEPART    '&
                            &,'VERTIC.DIVER    '&
                            &,'TKE             '&
                            &,'GRAUPEL         '&
                            &,'SNOW            '&
                            &,'RAIN            '&
                            &,'ICE_CRYSTAL     '&
                            &,'CLOUD_WATER     '/)
  character(len=16),DIMENSION(NVCLIM) :: CVCLIM= &
                                       &(/'SURFIND.TERREMER'&
                                        &,'SURFAEROS.SEA   '&
                                        &,'SURFAEROS.LAND  '&
                                        &,'SURFAEROS.SOOT  '&
                                        &,'SURFAEROS.DESERT'&
                                        &,'SURFA.OF.OZONE  '&
                                        &,'SURFB.OF.OZONE  '&
                                        &,'SURFC.OF.OZONE  '/)
  character(len=30) :: cfldname
  logical :: lspectral,lexists,lprt,lpearp,laearo

  ! Variables for FA files
  INTEGER            :: ITYPTR, KTRONC, INLATI, INXLON, INIVER
  INTEGER            :: IIMAXLEV,IIMAXTRUNC,IIMAXGL,IIMAXLON
  INTEGER            :: IDATE(11)
  INTEGER, DIMENSION(:), ALLOCATABLE   :: INLOPA, INOZPA
  REAL(KIND=JPRB)    :: ZSLAPO, ZCLOPO, ZSLOPO, ZCODIL, ZREFER
  REAL(KIND=JPRB)   , DIMENSION(:), ALLOCATABLE :: ZSINLA, ZAHYBR, ZBHYBR
  LOGICAL :: LLGARD

  !#include "abor1.intfb.h"

  NAMELIST/NAMIC/NBPERT,LPEARP,LAEARO,ZSCALE,ZSCALEAE,NBLEV

  !-------------- Read namelists ---------------------------------

  OPEN(4,FILE='nampert')
  REWIND(4)
  READ(4,NAMIC)
  CLOSE(4)

  WRITE(NULOUT,'('' [ADDEDA] /NAMIC/ ----------------'')')
  WRITE(NULOUT,'('' [ADDEDA] /NAMIC/ NBPERT  = '',I3)') NBPERT
  WRITE(NULOUT,'('' [ADDEDA] /NAMIC/ ZSCALE  = '',F4.1)') ZSCALE
  WRITE(NULOUT,'('' [ADDEDA] /NAMIC/ NBLEV  = '',I3)') NBLEV(:)
  WRITE(NULOUT,'('' [ADDEDA] /NAMIC/ ZSCALEAE  = '',F4.1)') ZSCALEAE
  WRITE(NULOUT,*)' LPEARP= ', LPEARP
  WRITE(NULOUT,*)' LAEARO= ', LAEARO  

  if(NBLEV(2)<NBLEV(1)) call abor1('error nlev2 must be >= nlev1 ')
  if(NBLEV(3)<NBLEV(2)) call abor1('error nlev3 must be >= nlev2 ')
  if(NBLEV(4)<NBLEV(3)) call abor1('error nlev4 must be >= nlev3 ')

  if(NBPERT>maxmb) call abor1('error: too many EDA files to open simultaneously.')
  allocate(ifeda(1:NBPERT))
  do jj=1,NBPERT
    ifeda(jj)=10+jj-1         ! define logical units of input PEARP files
  enddo

  allocate(ifae(1:NBPERT))
  do jj=1,NBPERT
    ifae(jj)=10+NBPERT+jj-1         ! define logical units of input EDA files
  enddo

  ! In this version, we produce exactly as many output perturbs as input EDAs.
  allocate(ifens(1:NBPERT))
  do jj=1,NBPERT
    ifens(jj)=10+maxmb+jj          ! define logical units of output ensemble files
                                             ! avoiding overlap with PEARP and EDA units
  enddo

  WRITE(NULOUT,*) 'allocating field buffers, max fieldsize=',nbig
  allocate(zref(nbig),zavg(nbig),zeda(1:NBPERT,nbig),zavgae(nbig),zae(1:NBPERT,nbig),zens(nbig))

  ! Read & process all requested fields using FA software layer

  WRITE(NULOUT,*) ' --------------------- FA input ---------------------'

  ! Open all FA files

  call fanmsg(0,1)            ! reduce FA verbosity
  CFREF='ICMSHFCSTINIT'
  WRITE(NULOUT,*) 'Opening input ref file name=',trim(cfref)
  call faitou(iret,iref,.true.,trim(cfref),'OLD',.true.,.true.,0,24,idummy,'ARP')
  call lfimst(iret,iref,.false.)   ! disable stats printout on close

  ! Limites logiciel
  CALL FALIMU(IIMAXLEV,IIMAXTRUNC,IIMAXGL,IIMAXLON)

  ALLOCATE(INLOPA(IIMAXGL))
  ALLOCATE(INOZPA(IIMAXGL))
  ALLOCATE(ZSINLA(IIMAXGL))
  ALLOCATE(ZAHYBR(0:IIMAXLEV))
  ALLOCATE(ZBHYBR(0:IIMAXLEV))

  ! Get the CADRE of the analysis file
  CALL FACIES('ARP',ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,KTRONC,INLATI,INXLON,INLOPA,INOZPA,ZSINLA,&
                         INIVER,ZREFER,ZAHYBR,ZBHYBR,LLGARD)
  CALL FADIES(iret,iref,IDATE)   
  
  ! Set up cadre for output files
  CALL FACADE('ALD',ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,KTRONC,INLATI,INXLON,INLOPA,INOZPA,ZSINLA,&
                        INIVER,ZREFER,ZAHYBR,ZBHYBR,LLGARD)

  ! Create output ensemble files
  CFENS='ICMSHAROINI_'
  do jj=1,NBPERT
    write(cmb,fmt='(i3.3)') jj
    WRITE(NULOUT,*) 'Creating output ens  file no',jj,'name=',trim(cfens)//trim(cmb)
    call faitou(iret,ifens(jj),.true.,trim(cfens)//trim(cmb),'NEW',.true.,.true.,0,24,idummy,'ALD')
    call lfimst(iret,ifens(jj),.false.)   ! disable stats printout on close
    CALL FANDAR(iret,ifens(jj),IDATE)
    CALL FAUTIF(iret,ifens(jj),'ALD')
  enddo

  DEALLOCATE(INLOPA)
  DEALLOCATE(INOZPA)
  DEALLOCATE(ZSINLA)
  DEALLOCATE(ZAHYBR)
  DEALLOCATE(ZBHYBR)

  ! Copy required fields on output files
  ! ----------------------------------------------------
  ! Scan field requests
  icnt=0 ; lprt=.true.        ! print counter & print flag
  DO JVAR=1,NVAR
    cfldname=CVAR(JVAR)
    clevtype='S'
    if(trim(cfldname)=='SURFGEOPOTEN')then
      clevtype='SPEC'       ! special case
    else if(trim(cfldname)=='SURFTEMPERATURE') then
      clevtype='SURF' ; cfldname='TEMPERATURE'
    else if(trim(cfldname)=='SURFRESERV.NEIGE') then
      clevtype='SURF' ; cfldname='RESERV.NEIGE'
    else if(trim(cfldname)=='SURFPRESSION') then
      clevtype='SURF' ; cfldname='PRESSION'
    endif
    do jlev=1,INIVER
      icnt=icnt+1 ; if(icnt>10*iverb) lprt=.false. 
      WRITE(NULOUT,*) ' copy field: ',trim(cfldname),'    level:',jlev
      ! write unperturbed ensemble members
      do jj=1,NBPERT
        call facoch(iret,iref,ifens(jj),trim(clevtype),jlev,trim(cfldname))
      enddo

      if((trim(clevtype)=='SURF').OR.(trim(clevtype)=='SPEC')) exit

    enddo
  enddo

  ! COPY CLIMATOLOGICAL FIELDS 
  jlev=1
  DO jvar=1,NVCLIM
    clevtype=CVCLIM(jvar)(1:4)
    cfldname=CVCLIM(jvar)(5:16)
    WRITE(NULOUT,*) 'Write grid-point field '&
       & ,trim(clevtype),jlev,trim(cfldname)
    do jj=1,NBPERT       
      call facoch(iret,iref,ifens(jj),trim(clevtype),jlev,trim(cfldname))
    enddo 
  ENDDO
  
  zpearp=0.0_JPRB
  zaearo=0.0_JPRB

  ! Add perturbations to selected fields
  ! Scan field requests
  icnt=0 ; lprt=.true.        ! print counter & print flag
  DO JVAR=1,NVARPERT
    cfldname=CVAR(JVAR)
    clevtype='S'
    if(trim(cfldname)=='SURFPRESSION')then
      clevtype='SURF' ; cfldname='PRESSION'       ! special case
    endif
    do jlev=1,INIVER
      icnt=icnt+1 ; if(icnt>10*iverb) lprt=.false.

      ! Read this field from analysis file
      WRITE(NULOUT,*) ' process field: ',trim(cfldname),'    level:',jlev
      call fanion(iret,iref,clevtype,jlev,trim(cfldname),lexists,lspectral, &
                  idummy,idummy,idummy,idummy)
      if(.not.lexists) call abor1('addeda error: record not found in ana file.')
      !if(.not.lspectral) call abor1('addeda error: ana field is not spectral.')
      call facile(iret,iref,clevtype,jlev,trim(cfldname),zref,lspectral)
      if(lprt) WRITE(NULOUT,'(''   read ref spectral field, values='',10(2x,g14.7))') (zref(jj),jj=1,10)

      ! Read this field from PEARP files & compute PEARP mean
      if (LPEARP) THEN
        ! Pas de perturb d'humidite avec PEARP
        if (JVAR<NVARPERT) THEN
          zpearp=1.
          zavg(:)=0.
          CFEDA='ICMSHPEARP_'
          do jj=1,NBPERT
            write(cmb,fmt='(i3.3)') jj
            if(lprt) WRITE(NULOUT,*) 'Opening input EDA file no',jj,' name=',trim(cfeda)//trim(cmb)
            call faitou(iret,ifeda(jj),.true.,trim(cfeda)//trim(cmb),'OLD',.true.,.true.,0,24,idummy,'EDA')
            call lfimst(iret,ifeda(jj),.false.)   ! disable stats printout on close
            call fanion(iret,ifeda(jj),clevtype,jlev,trim(cfldname),lexists,lspectral, &
                  idummy,idummy,idummy,idummy)
            if(.not.lexists) call abor1('addeda error: record not found in eda file.')
            if(.not.lspectral) call abor1('addeda error: eda field is not spectral.')
            call facile(iret,ifeda(jj),clevtype,jlev,trim(cfldname),zeda(jj,:),lspectral)
            call fairme(iret,ifeda(jj),'KEEP')
            if(lprt) WRITE(NULOUT,'(''   read EDA spectral field, values='',10(2x,g14.7))') (zeda(jj,jk),jk=1,10)
            zavg(:)=zavg(:)+zeda(jj,:)
          enddo

          ! Compute EDA mean
          zavg(:)=zavg(:)/real(NBPERT)
          if(lprt) WRITE(NULOUT,'(''   computed EDA average,    values='',10(2x,g14.7))') (zavg(jj),jj=1,10)
          WRITE(NULOUT,'(''   computed EDA average,    values='',10(2x,g14.7))') (zavg(jj),jj=1,10)
     
          ! Compute vertical masking factor
          zz=1.
          if ((trim(clevtype)/='SURF')) then
            if((jlev>=NBLEV(1)).and.(jlev<NBLEV(2))) zz= real(jlev-NBLEV(1)) / ( tiny(zz) + real(NBLEV(2)-NBLEV(1)))
            if((jlev>NBLEV(3)).and.(jlev<=NBLEV(4))) zz= real(NBLEV(4)-jlev) / ( tiny(zz) + real(NBLEV(4)-NBLEV(3)))
            if(jlev<NBLEV(1)) zz=0.
            if(jlev>NBLEV(4)) zz=0.
          endif

          WRITE(NULOUT,*) ' vertical mask = ', zz
        ENDIF
      ENDIF

      if (LAEARO) THEN
        zaearo=1.
        CFAE='ICMSHAEARO_'
        zavgae(:)=0.
        do jj=1,NBPERT
          write(cmb,fmt='(i3.3)') jj
          WRITE(NULOUT,*) 'Opening input AEARO file name=',trim(CFAE)//trim(cmb)
          call faitou(iret,ifae(jj),.true.,trim(cfae)//trim(cmb),'OLD',.true.,.true.,0,24,idummy,'ARO')
          call lfimst(iret,ifae(jj),.false.)   ! disable stats printout on close
          call fanion(iret,ifae(jj),clevtype,jlev,trim(cfldname),lexists,lspectral, &
                  idummy,idummy,idummy,idummy)
          if(.not.lexists) call abor1('addeda error: record not found in aearo file.')
          !if(.not.lspectral) call abor1('addeda error: ana field is not spectral.')
          call facile(iret,ifae(jj),clevtype,jlev,trim(cfldname),zae(jj,:),lspectral)
          WRITE(NULOUT,'(''   AEARO spectral field no.'',i3,'' values='',10(2x,g14.7))') jj,(zae(jj,jk),jk=1,10)
          call fairme(iret,ifae(jj),'KEEP')
          zavgae(:)=zavgae(:)+zae(jj,:)
        enddo

        ! Compute ae mean
        zavgae(:)=zavgae(:)/real(NBPERT)
        WRITE(NULOUT,'(''   computed AE average, values='',10(2x,g14.7))') (zavgae(jj),jj=1,10)

        ! Vertical modulation : no vertical masking factor with AROME EDA
        zzae=1.
      ENDIF
      
      ! write perturbed ensemble members
      do jj=1,NBPERT
        zens(:)= zref(:) + zpearp* (zz * zscale * ( zeda(jj,:) - zavg(:) )) + zaearo* (zzae * zscaleae * ( zae(jj,:) - zavgae(:) ))
        if(lprt) WRITE(NULOUT,*) '  building ens member no.',jj,' using rescaled EDA no.',jj
        if(lprt) WRITE(NULOUT,'(''   made perturbed  field no.'',i3,'' values='',10(2x,g14.7))') jj,(zens(jk),jk=1,10)
        call faienc(iret,ifens(jj),clevtype,jlev,trim(cfldname),zens,lspectral)
      enddo

      if(trim(clevtype)=='SURF') exit           ! only one iteration for surface pressure

    enddo ! lev
 
  enddo ! var

  call fairme(iret,iref,'KEEP')

  do jj=1,NBPERT
    call fairme(iret,ifens(jj),'KEEP')
  enddo

  DEALLOCATE(zref)
  DEALLOCATE(zens)
  DEALLOCATE(zeda)
  DEALLOCATE(zavg)
  DEALLOCATE(zae)
  DEALLOCATE(zavgae)
  DEALLOCATE(ifeda)
  DEALLOCATE(ifae)
  DEALLOCATE(ifens)

end program addpearp
=======
program addpearp

! Purpose
! -------
! Create PEARO initial perturbations by adding to the Arome analysis PEARP 
! perturbations

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMLUN  , ONLY : NULOUT

  implicit none
  ! --------------------------
  integer(KIND=JPIM),parameter :: iref=71   ! logical unit of ref state
  integer(KIND=JPIM),parameter :: maxmb=100       ! max allowed ensemble size on input or output
  integer(KIND=JPIM),parameter :: iverb=2      !   verbosity level
  integer(KIND=JPIM),parameter :: NVAR=16
  integer(KIND=JPIM),parameter :: NVARPERT=5
  integer(KIND=JPIM),parameter :: NVCLIM=8
  integer(KIND=JPIM), parameter :: nbig=2500000       ! max number of spectral/grid values
  integer(KIND=JPIM),allocatable :: ifeda(:)  !      units of input EDAs
  integer(KIND=JPIM),allocatable :: ifae(:)  !      units of input AEARO
  integer(KIND=JPIM),allocatable :: ifens(:)  !              of output ensemble ICs
  integer(KIND=JPIM) :: iret,ierr,idummy,jj,jk,jlev,icnt,jvar
  integer(KIND=JPIM) :: NBPERT
  integer(KIND=JPIM),dimension(4) :: NBLEV           ! level modulation function
  real(KIND=JPRB),allocatable :: zref(:),zeda(:,:),zae(:,:),zens(:),zavg(:),zavgae(:)
  real(KIND=JPRB) :: zscale,zscaleae,zz,zzae,zpearp,zaearo
  character(len=200) :: cfref,cfeda,cfens,cfae
  character(len=3) :: cmb
  character(len=3) :: clev
  character(len=16) :: clevtype
  character(len=16),DIMENSION(NVAR) :: CVAR=(/'TEMPERATURE     '&
                            &,'WIND.U.PHYS     '&
                            &,'WIND.V.PHYS     '&
                            &,'SURFPRESSION    '&
                            &,'HUMI.SPECIFI    '&
                            &,'SURFGEOPOTEN    '&
                            &,'SURFTEMPERATURE '&
                            &,'SURFRESERV.NEIGE'&
                            &,'PRESS.DEPART    '&
                            &,'VERTIC.DIVER    '&
                            &,'TKE             '&
                            &,'GRAUPEL         '&
                            &,'SNOW            '&
                            &,'RAIN            '&
                            &,'ICE_CRYSTAL     '&
                            &,'CLOUD_WATER     '/)
  character(len=16),DIMENSION(NVCLIM) :: CVCLIM=(/'SURFIND.TERREMER'&
                                        &,'SURFAEROS.SEA   '&
                                        &,'SURFAEROS.LAND  '&
                                        &,'SURFAEROS.SOOT  '&
                                        &,'SURFAEROS.DESERT'&
                                        &,'SURFA.OF.OZONE  '&
                                        &,'SURFB.OF.OZONE  '&
                                        &,'SURFC.OF.OZONE  '/)
  character(len=30) :: cfldname
  logical :: lspectral,lexists,lprt,lpearp,laearo

  ! Variables for FA files
  INTEGER            :: ITYPTR, KTRONC, INLATI, INXLON, INIVER
  INTEGER            :: IIMAXLEV,IIMAXTRUNC,IIMAXGL,IIMAXLON
  INTEGER            :: IDATE(11)
  INTEGER, DIMENSION(:), ALLOCATABLE   :: INLOPA, INOZPA
  REAL(KIND=JPRB)    :: ZSLAPO, ZCLOPO, ZSLOPO, ZCODIL, ZREFER
  REAL(KIND=JPRB)   , DIMENSION(:), ALLOCATABLE :: ZSINLA, ZAHYBR, ZBHYBR
  LOGICAL :: LLGARD

  !#include "abor1.intfb.h"

  NAMELIST/NAMIC/NBPERT,LPEARP,LAEARO,ZSCALE,ZSCALEAE,NBLEV

  !-------------- Read namelists ---------------------------------

  OPEN(4,FILE='nampert')
  REWIND(4)
  READ(4,NAMIC)
  CLOSE(4)

  WRITE(NULOUT,'('' [ADDEDA] /NAMIC/ ----------------'')')
  WRITE(NULOUT,'('' [ADDEDA] /NAMIC/ NBPERT  = '',I3)') NBPERT
  WRITE(NULOUT,'('' [ADDEDA] /NAMIC/ ZSCALE  = '',F4.1)') ZSCALE
  WRITE(NULOUT,'('' [ADDEDA] /NAMIC/ NBLEV  = '',I3)') NBLEV(:)
  WRITE(NULOUT,'('' [ADDEDA] /NAMIC/ ZSCALEAE  = '',F4.1)') ZSCALEAE
  WRITE(NULOUT,*)' LPEARP= ', LPEARP
  WRITE(NULOUT,*)' LAEARO= ', LAEARO  

  if(NBLEV(2)<NBLEV(1)) call abor1('error nlev2 must be >= nlev1 ')
  if(NBLEV(3)<NBLEV(2)) call abor1('error nlev3 must be >= nlev2 ')
  if(NBLEV(4)<NBLEV(3)) call abor1('error nlev4 must be >= nlev3 ')

  if(NBPERT>maxmb) call abor1('error: too many EDA files to open simultaneously.')
  allocate(ifeda(1:NBPERT))
  do jj=1,NBPERT
    ifeda(jj)=10+jj-1         ! define logical units of input PEARP files
  enddo

  allocate(ifae(1:NBPERT))
  do jj=1,NBPERT
    ifae(jj)=10+NBPERT+jj-1         ! define logical units of input EDA files
  enddo

  ! In this version, we produce exactly as many output perturbs as input EDAs.
  allocate(ifens(1:NBPERT))
  do jj=1,NBPERT
    ifens(jj)=10+maxmb+jj          ! define logical units of output ensemble files
                                             ! avoiding overlap with PEARP and EDA units
  enddo

  WRITE(NULOUT,*) 'allocating field buffers, max fieldsize=',nbig
  allocate(zref(nbig),zavg(nbig),zeda(1:NBPERT,nbig),zavgae(nbig),zae(1:NBPERT,nbig),zens(nbig))

  ! Read & process all requested fields using FA software layer

  WRITE(NULOUT,*) ' --------------------- FA input ---------------------'

  ! Open all FA files

  call fanmsg(0,1)            ! reduce FA verbosity
  CFREF='ICMSHFCSTINIT'
  WRITE(NULOUT,*) 'Opening input ref file name=',trim(cfref)
  call faitou(iret,iref,.true.,trim(cfref),'OLD',.true.,.true.,0,24,idummy,'ARP')
  call lfimst(iret,iref,.false.)   ! disable stats printout on close

  ! Limites logiciel
  CALL FALIMU(IIMAXLEV,IIMAXTRUNC,IIMAXGL,IIMAXLON)

  ALLOCATE(INLOPA(IIMAXGL))
  ALLOCATE(INOZPA(IIMAXGL))
  ALLOCATE(ZSINLA(IIMAXGL))
  ALLOCATE(ZAHYBR(0:IIMAXLEV))
  ALLOCATE(ZBHYBR(0:IIMAXLEV))

  ! Get the CADRE of the analysis file
  CALL FACIES('ARP',ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,KTRONC,INLATI,INXLON,INLOPA,INOZPA,ZSINLA,&
                         INIVER,ZREFER,ZAHYBR,ZBHYBR,LLGARD)
  CALL FADIES(iret,iref,IDATE)   
  
  ! Set up cadre for output files
  CALL FACADE('ALD',ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,KTRONC,INLATI,INXLON,INLOPA,INOZPA,ZSINLA,&
                        INIVER,ZREFER,ZAHYBR,ZBHYBR,LLGARD)

  ! Create output ensemble files
  CFENS='ICMSHAROINI_'
  do jj=1,NBPERT
    write(cmb,fmt='(i3.3)') jj
    WRITE(NULOUT,*) 'Creating output ens  file no',jj,'name=',trim(cfens)//trim(cmb)
    call faitou(iret,ifens(jj),.true.,trim(cfens)//trim(cmb),'NEW',.true.,.true.,0,24,idummy,'ALD')
    call lfimst(iret,ifens(jj),.false.)   ! disable stats printout on close
    CALL FANDAR(iret,ifens(jj),IDATE)
    CALL FAUTIF(iret,ifens(jj),'ALD')
  enddo

  DEALLOCATE(INLOPA)
  DEALLOCATE(INOZPA)
  DEALLOCATE(ZSINLA)
  DEALLOCATE(ZAHYBR)
  DEALLOCATE(ZBHYBR)

  ! Copy required fields on output files
  ! ----------------------------------------------------
  ! Scan field requests
  icnt=0 ; lprt=.true.        ! print counter & print flag
  DO JVAR=1,NVAR
    cfldname=CVAR(JVAR)
    clevtype='S'
    if(trim(cfldname)=='SURFGEOPOTEN')then
      clevtype='SPEC'       ! special case
    else if(trim(cfldname)=='SURFTEMPERATURE') then
      clevtype='SURF' ; cfldname='TEMPERATURE'
    else if(trim(cfldname)=='SURFRESERV.NEIGE') then
      clevtype='SURF' ; cfldname='RESERV.NEIGE'
    else if(trim(cfldname)=='SURFPRESSION') then
      clevtype='SURF' ; cfldname='PRESSION'
    endif
    do jlev=1,INIVER
      icnt=icnt+1 ; if(icnt>10*iverb) lprt=.false. 
      WRITE(NULOUT,*) ' copy field: ',trim(cfldname),'    level:',jlev
      ! write unperturbed ensemble members
      do jj=1,NBPERT
        call facoch(iret,iref,ifens(jj),trim(clevtype),jlev,trim(cfldname))
      enddo

      if((trim(clevtype)=='SURF').OR.(trim(clevtype)=='SPEC')) exit

    enddo
  enddo

  ! COPY CLIMATOLOGICAL FIELDS 
  jlev=1
  DO jvar=1,NVCLIM
    clevtype=CVCLIM(jvar)(1:4)
    cfldname=CVCLIM(jvar)(5:16)
    WRITE(NULOUT,*) 'Write grid-point field '&
       & ,trim(clevtype),jlev,trim(cfldname)
    do jj=1,NBPERT       
      call facoch(iret,iref,ifens(jj),trim(clevtype),jlev,trim(cfldname))
    enddo 
  ENDDO
  
  zpearp=0.0_JPRB
  zaearo=0.0_JPRB

  ! Add perturbations to selected fields
  ! Scan field requests
  icnt=0 ; lprt=.true.        ! print counter & print flag
  DO JVAR=1,NVARPERT
    cfldname=CVAR(JVAR)
    clevtype='S'
    if(trim(cfldname)=='SURFPRESSION')then
      clevtype='SURF' ; cfldname='PRESSION'       ! special case
    endif
    do jlev=1,INIVER
      icnt=icnt+1 ; if(icnt>10*iverb) lprt=.false.

      ! Read this field from analysis file
      WRITE(NULOUT,*) ' process field: ',trim(cfldname),'    level:',jlev
      call fanion(iret,iref,clevtype,jlev,trim(cfldname),lexists,lspectral, &
                  idummy,idummy,idummy,idummy)
      if(.not.lexists) call abor1('addeda error: record not found in ana file.')
      !if(.not.lspectral) call abor1('addeda error: ana field is not spectral.')
      call facile(iret,iref,clevtype,jlev,trim(cfldname),zref,lspectral)
      if(lprt) WRITE(NULOUT,'(''   read ref spectral field, values='',10(2x,g14.7))') (zref(jj),jj=1,10)

      ! Read this field from PEARP files & compute PEARP mean
      if (LPEARP) THEN
        ! Pas de perturb d'humidite avec PEARP
        if (JVAR<NVARPERT) THEN
          zpearp=1.
          zavg(:)=0.
          CFEDA='ICMSHPEARP_'
          do jj=1,NBPERT
            write(cmb,fmt='(i3.3)') jj
            if(lprt) WRITE(NULOUT,*) 'Opening input EDA file no',jj,' name=',trim(cfeda)//trim(cmb)
            call faitou(iret,ifeda(jj),.true.,trim(cfeda)//trim(cmb),'OLD',.true.,.true.,0,24,idummy,'EDA')
            call lfimst(iret,ifeda(jj),.false.)   ! disable stats printout on close
            call fanion(iret,ifeda(jj),clevtype,jlev,trim(cfldname),lexists,lspectral, &
                  idummy,idummy,idummy,idummy)
            if(.not.lexists) call abor1('addeda error: record not found in eda file.')
            if(.not.lspectral) call abor1('addeda error: eda field is not spectral.')
            call facile(iret,ifeda(jj),clevtype,jlev,trim(cfldname),zeda(jj,:),lspectral)
            call fairme(iret,ifeda(jj),'KEEP')
            if(lprt) WRITE(NULOUT,'(''   read EDA spectral field, values='',10(2x,g14.7))') (zeda(jj,jk),jk=1,10)
            zavg(:)=zavg(:)+zeda(jj,:)
          enddo

          ! Compute EDA mean
          zavg(:)=zavg(:)/real(NBPERT)
          if(lprt) WRITE(NULOUT,'(''   computed EDA average,    values='',10(2x,g14.7))') (zavg(jj),jj=1,10)
          WRITE(NULOUT,'(''   computed EDA average,    values='',10(2x,g14.7))') (zavg(jj),jj=1,10)
     
          ! Compute vertical masking factor
          zz=1.
          if ((trim(clevtype)/='SURF')) then
            if((jlev>=NBLEV(1)).and.(jlev<NBLEV(2))) zz= real(jlev-NBLEV(1)) / ( tiny(zz) + real(NBLEV(2)-NBLEV(1)))
            if((jlev>NBLEV(3)).and.(jlev<=NBLEV(4))) zz= real(NBLEV(4)-jlev) / ( tiny(zz) + real(NBLEV(4)-NBLEV(3)))
            if(jlev<NBLEV(1)) zz=0.
            if(jlev>NBLEV(4)) zz=0.
          endif

          WRITE(NULOUT,*) ' vertical mask = ', zz
        ENDIF
      ENDIF

      if (LAEARO) THEN
        zaearo=1.
        CFAE='ICMSHAEARO_'
        zavgae(:)=0.
        do jj=1,NBPERT
          write(cmb,fmt='(i3.3)') jj
          WRITE(NULOUT,*) 'Opening input AEARO file name=',trim(CFAE)//trim(cmb)
          call faitou(iret,ifae(jj),.true.,trim(cfae)//trim(cmb),'OLD',.true.,.true.,0,24,idummy,'ARO')
          call lfimst(iret,ifae(jj),.false.)   ! disable stats printout on close
          call fanion(iret,ifae(jj),clevtype,jlev,trim(cfldname),lexists,lspectral, &
                  idummy,idummy,idummy,idummy)
          if(.not.lexists) call abor1('addeda error: record not found in aearo file.')
          !if(.not.lspectral) call abor1('addeda error: ana field is not spectral.')
          call facile(iret,ifae(jj),clevtype,jlev,trim(cfldname),zae(jj,:),lspectral)
          WRITE(NULOUT,'(''   AEARO spectral field no.'',i3,'' values='',10(2x,g14.7))') jj,(zae(jj,jk),jk=1,10)
          call fairme(iret,ifae(jj),'KEEP')
          zavgae(:)=zavgae(:)+zae(jj,:)
        enddo

        ! Compute ae mean
        zavgae(:)=zavgae(:)/real(NBPERT)
        WRITE(NULOUT,'(''   computed AE average, values='',10(2x,g14.7))') (zavgae(jj),jj=1,10)

        ! Vertical modulation : no vertical masking factor with AROME EDA
        zzae=1.
      ENDIF
      
      ! write perturbed ensemble members
      do jj=1,NBPERT
        zens(:)= zref(:) + zpearp* (zz * zscale * ( zeda(jj,:) - zavg(:) )) + zaearo* (zzae * zscaleae * ( zae(jj,:) - zavgae(:) ))
        if(lprt) WRITE(NULOUT,*) '  building ens member no.',jj,' using rescaled EDA no.',jj
        if(lprt) WRITE(NULOUT,'(''   made perturbed  field no.'',i3,'' values='',10(2x,g14.7))') jj,(zens(jk),jk=1,10)
        call faienc(iret,ifens(jj),clevtype,jlev,trim(cfldname),zens,lspectral)
      enddo

      if(trim(clevtype)=='SURF') exit           ! only one iteration for surface pressure

    enddo ! lev
 
  enddo ! var

  call fairme(iret,iref,'KEEP')

  do jj=1,NBPERT
    call fairme(iret,ifens(jj),'KEEP')
  enddo

  DEALLOCATE(zref)
  DEALLOCATE(zens)
  DEALLOCATE(zeda)
  DEALLOCATE(zavg)
  DEALLOCATE(zae)
  DEALLOCATE(zavgae)
  DEALLOCATE(ifeda)
  DEALLOCATE(ifae)
  DEALLOCATE(ifens)

end program addpearp
>>>>>>> mf-CY46T1_bf.02
