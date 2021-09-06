SUBROUTINE cape(cape_ind,nreadkey,readkey,geo,af,bf,allfld)

 ! 
 ! Calculate CAPE
 !
 ! Trygve Aspelien, MET, Jul 2013

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : soft_check_key,print_grib_api_key
 USE konstants,        ONLY : rair
 USE namelist_control, ONLY : printlev
 IMPLICIT NONE

 ! Input
 INTEGER(KIND=JPIM),                                          INTENT(IN   ) :: cape_ind
 INTEGER(KIND=JPIM),                                          INTENT(IN   ) :: nreadkey
 TYPE(grib_api_key),                                          INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),                                              INTENT(IN   ) :: geo
 REAL(KIND=JPRB),DIMENSION(geo%nlev),                         INTENT(IN   ) :: af
 REAL(KIND=JPRB),DIMENSION(geo%nlev),                         INTENT(IN   ) :: bf
 REAL(KIND=JPRB),TARGET,DIMENSION(geo%nlon,geo%nlat,nreadkey),INTENT(INOUT) :: allfld

 ! Local
 INTEGER(KIND=JPIM)                                     :: i,ii,jj,ts_ind,qs_ind
 REAL(KIND=JPRB), DIMENSION(geo%nlon,geo%nlat)          :: tpc,t,q,ps,qpc
 REAL(KIND=JPRB)                                        :: deltap,p1,p2
 REAL(KIND=JPRB)                                        :: tp,tair
 REAL(KIND=JPRB)                                        :: qair,qp
 LOGICAL,DIMENSION(geo%nlon,geo%nlat)                   :: lsat
 TYPE(grib_api_key)                                          :: key

 REAL(KIND=JPRB),external :: tparcel,tv,qsat

 ! First set lower boundary conditions for surface temperature and humidity
 ts_ind=-1
 key%shortname = 't'
 key%level     = 000
 key%levtype   = 'heightAboveGround'
 key%tri = 000
 CALL soft_check_key(key,readkey,nreadkey)
 IF ( key%pos /= -1  ) THEN
   ts_ind=key%pos
   IF ( printlev > 0 ) WRITE(*,*) 'Using T0M as surface temperature for CAPE'
 ELSE
   key%level = 002
   CALL soft_check_key(key,readkey,nreadkey)
   IF ( key%pos /= -1  ) THEN
     ts_ind=key%pos
     IF ( printlev > 0 ) WRITE(*,*) 'Using T2M as surface temperature for CAPE'
   ENDIF 
 ENDIF

 qs_ind=-1
 key%shortname = 'q'
 key%level     = 000
 key%levtype   = 'heightAboveGround'
 key%tri       = 000
 CALL soft_check_key(key,readkey,nreadkey)
 IF ( key%pos /= -1  ) THEN
   qs_ind=key%pos
   IF ( printlev > 0 ) WRITE(*,*) 'Using Q0M as surface temperature for CAPE'
 ELSE
   key%level = 002
   CALL soft_check_key(key,readkey,nreadkey)
   IF ( key%pos /= -1  ) THEN
     qs_ind=key%pos
     IF ( printlev > 0 ) WRITE(*,*) 'Using Q2M as surface temperature for CAPE'
   ENDIF
 ENDIF

 ! Don't do CAPE if no surface temperature and humidity found
 IF (( ts_ind == -1 ) .OR. ( qs_ind == -1 )) THEN
   IF ( printlev > 0 ) write(*,*) 'Disabling CAPE computation because surface temperature and humidity not found'
 ELSE

   ! Find ps
   key%shortname = 'pres'
   key%level     = 000
   key%levtype   = 'heightAboveGround'
   key%tri       = 000
   CALL soft_check_key(key,readkey,nreadkey)
   IF ( key%pos == -1 ) THEN
      key%level = 1
      key%levtype = 'hybrid'
      CALL soft_check_key(key,readkey,nreadkey)
      IF ( key%pos == -1 ) THEN
        WRITE(6,*)'Could not find PS'
        CALL abort
      ENDIF
   ENDIF
  
   ps(:,:) = allfld(:,:,key%pos)
   IF ( MAXVAL(ps) < 100._jprb ) ps = EXP(ps)

   !
   ! Find appropriate atmospheric fields and calculate + sum CAPE in each level
   !
   key%levtype = 'hybrid'
   DO i=geo%nlev,1,-1

     key%level = i
     key%shortname = 't'
     CALL soft_check_key(key,readkey,nreadkey)
     IF ( key%pos == -1 ) THEN
        CALL print_grib_api_key('Missing:',key)
        CALL abort
     ELSE
        t(:,:) = allfld(:,:,key%pos)
     ENDIF

     key%shortname = 'q'
     CALL soft_check_key(key,readkey,nreadkey)
     IF ( key%pos == -1 ) THEN
        CALL print_grib_api_key('Missing:',key)
        CALL abort
     ELSE
        q(:,:) = allfld(:,:,key%pos)
     ENDIF

     ! Initalize
     IF ( i == geo%nlev ) THEN
       IF ( printlev > 0 ) WRITE(*,*) 'Initializing Calculating of CAPE'
       allfld(:,:,cape_ind)=0._JPRB
       lsat(:,:)=.false.
       tpc(:,:)=allfld(:,:,ts_ind)
       qpc(:,:)=allfld(:,:,qs_ind)
     ENDIF
     IF ( i > 1 ) THEN
       IF ( printlev > 0 ) WRITE(*,*) 'Calculating CAPE for level ',i
       DO ii=1,geo%nlon
         DO jj=1,geo%nlat
           IF ( i == geo%nlev ) THEN
             p1=ps(ii,jj)
             p2=af(i) + bf(i) * ps(ii,jj)
           ELSE
             p1=af(i)   + (bf(i)   * ps(ii,jj))
             p2=af(i-1) + (bf(i-1) * ps(ii,jj))
           ENDIF
           tair=t(ii,jj)
           qair=q(ii,jj)
           deltap=p1-p2
           tp=tpc(ii,jj)
           qp=qpc(ii,jj)

           ! Calculate air parcel temperature for this level
           IF (printlev > 2 ) THEN
             ! Diagnostics for air parcel calculations
             IF (( ii == 1 ) .AND. (jj == 1 )) THEN
               WRITE(*,*) ii,jj,tp,qp,qsat(tp,p1),p1,p2,deltap,lsat(ii,jj)
               WRITE(*,'(A,F6.1,A,F6.1,A,F6.2,A,F6.2,A,L1)') &
                    'Air parcel: ',tp-273.16,' ',p1/100.,' ',qp*1000.,' ',qsat(tp,p1)*1000.,' ',lsat(ii,jj)
             ENDIF
           ENDIF
           tp=tparcel(tp,qp,p1,deltap,lsat(ii,jj))
           ! Calculate CAPE for this level
           IF (lsat(ii,jj) ) THEN
             IF (tv(tp,qp) > tv(tair,qair)) THEN
               !CAPE=SUM( (Tv' - Tv ) * R ln ( pi/pi+1 )
               allfld(ii,jj,cape_ind)=allfld(ii,jj,cape_ind)+((tv(tp,qp)-tv(tair,qair))*rair*log(p1/p2))
               ! Diagnostics
               IF ( printlev > 2 )  THEN
                 WRITE(*,*)
                 WRITE(*,*) 'CAPE in point ',ii,jj,i,allfld(ii,jj,cape_ind)
                 WRITE(*,*) 'PRESSURE:     ',ii,jj,i,p1,p2,deltap,p1/p2
                 WRITE(*,*) 'VALUES:       ',ii,jj,tp,tair,qp,qair,qsat(tp,p1)
                 WRITE(*,*) 'VALUES:       ',ii,jj,tv(tp,qp),tv(tair,qair)
                 WRITE(*,*) 'COMPONENTS:   ',ii,jj,tv(tp,qp)-tv(tair,qair),rair,log(p1/p2),&
                                            ((tv(tp,qp)-tv(tair,qair))*rair*log(p1/p2))
                 WRITE(*,*)
               ENDIF
             ENDIF
           ENDIF
           tpc(ii,jj)=tp             
         ENDDO
       ENDDO
     ENDIF
   ENDDO
 ENDIF

 RETURN

 END SUBROUTINE cape

 FUNCTION qsat(temp,press)
   USE glkind,    ONLY : jprb
   USE konstants, ONLY : epsilo
   IMPLICIT NONE
   REAL(KIND=JPRB), INTENT(IN) :: temp  ! K
   REAL(KIND=JPRB), INTENT(IN) :: press ! Pa
   REAL(KIND=JPRB)             :: qsat
   REAL(KIND=JPRB),external    :: esatRY

   qsat=epsilo*(esatRY(temp))/(press-esatRY(temp))
   !qsat=epsilo*(esat(temp))/(press-esat(temp))
 END FUNCTION qsat

 FUNCTION esat(temp)
   USE glkind,    ONLY : jprb
   IMPLICIT NONE
   REAL(KIND=JPRB), INTENT(IN) :: temp  ! K
   REAL,PARAMETER              :: xndegr=100._jprb
   INTEGER,PARAMETER           :: nstart=1316
   INTEGER,PARAMETER           :: nstop=37316
   REAL(KIND=JPRB)             :: estab_water
   REAL(KIND=JPRB)             :: esat
   REAL(KIND=JPRB) :: estab,destab ! to match mten qtorh.F common, qtorh.h uses JPRD tho
   REAL(KIND=JPRB) :: destabw,estabi,destabi ! to extend to match mten ESCOM.inc common
   COMMON/comtab/ estab(nstart:nstop),destab(nstart:nstop), &
        & estab_water(nstart:nstop), &
        & destabw(nstart:nstop),estabi(nstart:nstop),destabi(nstart:nstop)

   esat=estab_water(nint(xndegr*temp))
 END FUNCTION esat

 FUNCTION esatRY(temp)
   USE glkind,    ONLY : jprb
   IMPLICIT NONE
   REAL(KIND=JPRB), INTENT(IN) :: temp ! K
   REAL(KIND=JPRB)             :: tloc
   REAL(KIND=JPRB)             :: esatRY

   tloc=temp-273.16_JPRB
   ! Rogers & Yau 1989
   ! temperature in C
   ! esat is mb
   esatRY=6.112_JPRB*exp((17.67_JPRB*tloc)/(tloc+243.5_JPRB))
   ! Convert to Pa
   esatRY=esatRY*100._JPRB
 END FUNCTION esatRY

 ! Calculates the moist adiabat according to Elliassen in pressure coordinates
 FUNCTION moist_adiabat_temp(deltap,p,t)
   USE glkind,    ONLY : jprb
   USE konstants, ONLY : rair,cp,levap,epsilo
   IMPLICIT NONE
   REAL(KIND=JPRB), INTENT(IN)  :: deltap  ! Pa
   REAL(KIND=JPRB), INTENT(IN)  :: p       ! Pa 
   REAL(KIND=JPRB), INTENT(IN)  :: t       ! K
   REAL(KIND=JPRB)              :: moist_adiabat_temp
   REAL(KIND=JPRB)              :: psi,psi1,psi2,LvrRT,eLvrCpaT
   REAL(KIND=JPRB),external     :: dry_adiabat_p,qsat

   ! Set terms
   LvrRT=levap/(rair*t)
   eLvrCpaT=(epsilo*levap)/(cp*t)
   ! Psi nominator and de-nominator
   psi1=1+(LvrRT*qsat(t,p))
   psi2=1+(eLvrCpaT*LvrRT*qsat(t,p))
   ! Psi
   psi=psi1/psi2
   ! Moist adiabat new temperature
   moist_adiabat_temp=t+((dry_adiabat_p(p,t)*psi)*(-deltap))
 END FUNCTION moist_adiabat_temp

 ! Calculates the (delta T/delta p) of the dry adiabat according to Elliassen in pressure coordinates
 FUNCTION dry_adiabat_p(p,t)
   USE glkind,    ONLY : jprb
   USE konstants, ONLY : rair,cp
   IMPLICIT NONE
   REAL(KIND=JPRB), INTENT(IN)  :: p  ! Pa
   REAL(KIND=JPRB), INTENT(IN)  :: t  ! K
   REAL(KIND=JPRB)              :: RaT,pCpa
   REAL(KIND=JPRB)              :: dry_adiabat_p

   RaT=Rair*t
   pCpa=p*Cp
   dry_adiabat_p=RaT/pCpa
 END FUNCTION dry_adiabat_p

 ! Calculates the dry adiabat according to Elliassen in pressure coordinates
 FUNCTION dry_adiabat_temp(deltap,p,t)
   USE glkind, ONLY : jprb
   IMPLICIT NONE
   REAL(KIND=JPRB), INTENT(IN)  :: deltap ! Pa
   REAL(KIND=JPRB), INTENT(IN)  :: p      ! Pa
   REAL(KIND=JPRB), INTENT(IN)  :: t      ! K
   REAL(KIND=JPRB)              :: dry_adiabat_temp
   REAL(KIND=JPRB),external     :: dry_adiabat_p

   ! Dry adiabat new temperature
   dry_adiabat_temp=t+(dry_adiabat_p(p,t)*(-deltap))
 END FUNCTION dry_adiabat_temp

 FUNCTION tparcel(tpold,q,p,deltap,lcl)
   USE glkind, ONLY : jprb
   IMPLICIT NONE
   REAL(KIND=JPRB), INTENT(IN)      :: tpold  ! K
   REAL(KIND=JPRB), INTENT(IN)      :: q      
   REAL(KIND=JPRB), INTENT(IN)      :: p      ! Pa
   REAL(KIND=JPRB), INTENT(IN)      :: deltap ! Pa
   LOGICAL,INTENT(INOUT)            :: lcl
   REAL(KIND=JPRB)                  :: tparcel
   REAL(KIND=JPRB)                  :: qs
   REAL(KIND=JPRB),external         :: qsat,dry_adiabat_temp,moist_adiabat_temp
 
   ! Saturation water content for parcel temperature at this pressure
   qs=qsat(tpold,p)

   ! If saturation is reached and no LCL has yet been found, set LCL
   IF ((q >= qs ) .AND. ( .NOT. lcl)) THEN
     lcl=.TRUE.
   ENDIF

   ! Calculate parcel temperature for this pressure level dependent of dry or moist parcel
   IF ( lcl ) THEN
     tparcel=dry_adiabat_temp(deltap,p,tpold)
   ELSE
     tparcel=moist_adiabat_temp(deltap,p,tpold)
   ENDIF
 END FUNCTION tparcel

 FUNCTION tv(t,q)
   USE glkind, ONLY : jprb
   IMPLICIT NONE
   REAL(KIND=JPRB), INTENT(IN)      :: t
   REAL(KIND=JPRB), INTENT(IN)      :: q
   REAL(KIND=JPRB)                  :: tv

   tv=t*(1.0_JPRB+(0.61_JPRB*q))
 END FUNCTION tv
