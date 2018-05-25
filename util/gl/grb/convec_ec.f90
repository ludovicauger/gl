SUBROUTINE convec_ec(ctype,par_ind,nreadkey,readkey,geo, &
                     af,bf,ah,bh,allfld)

 ! 
 ! Calculate CIN and CAPE
 ! 
 ! ECMWF method, June 10 2016
 !

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : soft_check_key,print_gribkey
 USE konstants,        ONLY : gravit,rair, R, RMV, RMD, &
                              & RD, RETV, RATM, RKAPPA, &
                              ps,input_is_ecmwf,lprep_helpers

 USE namelist_control, ONLY : printlev
 IMPLICIT NONE

 ! Input
 CHARACTER(LEN=*),                                            INTENT(IN   ) :: ctype
 INTEGER(KIND=JPIM),                                          INTENT(IN   ) :: par_ind
 INTEGER(KIND=JPIM),                                          INTENT(IN   ) :: nreadkey
 TYPE(gribkey),                                               INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),                                              INTENT(IN   ) :: geo
 REAL(KIND=JPRB),DIMENSION(geo%nlev),                         INTENT(IN   ) :: af,bf
 REAL(KIND=JPRB),DIMENSION(geo%nlev+1),                       INTENT(IN   ) :: ah,bh
 REAL(KIND=JPRB),TARGET,DIMENSION(geo%nlon,geo%nlat,nreadkey),INTENT(INOUT) :: allfld

 ! Local
 LOGICAL, SAVE :: first_call = .TRUE.
 INTEGER(KIND=JPIM)                                     :: i,ii,jj,kk
 INTEGER(KIND=JPIM)                                     :: NJKT1,NJKT2
 REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:), SAVE     :: zcin2,cape
 REAL(KIND=JPRB), DIMENSION(geo%nlon,geo%nlat)          :: ZTMIX,ZTHMIX,ZQMIX,ZPMIX,ZTHETEU
 REAL(KIND=JPRB), DIMENSION(geo%nlev,geo%nlon,geo%nlat) :: t,q,pf,ZCAPE,ZCIN,ZTHETAD
 REAL(KIND=JPRB),DIMENSION(geo%nlev+1,geo%nlon,geo%nlat):: ph
 REAL(KIND=JPRB), DIMENSION(geo%nlev)                   :: psta
 REAL(KIND=JPRB)                                        :: ZRPAP,ZQS,ZTHETES,ZDP,ZTEMP
 REAL(KIND=JPRB)                                        :: ZDZ,FOELDCP,FOEEWM 
 LOGICAL,DIMENSION(geo%nlev,geo%nlon,geo%nlat)          :: LLPAP
 LOGICAL,DIMENSION(geo%nlon,geo%nlat)                   :: LLZ
 TYPE(gribkey)                                          :: key

 !-----------------------------------------------------------------------------------------------

 WRITE(6,*)'Calculate ',TRIM(ctype)

 IF ( lprep_helpers ) CALL prep_pressure

 IF ( first_call ) THEN
  ALLOCATE( zcin2(geo%nlon,geo%nlat), &
         & cape(geo%nlon,geo%nlat))
  zcin2(:,:)=-1000.0_JPRB
   cape(:,:)=0._JPRB    
 ELSE
  SELECT CASE(ctype)
  CASE('CIN')
   allfld(:,:,par_ind)= -zcin2(:,:)
  CASE('CAPE')
   allfld(:,:,par_ind)=cape(:,:)
  END SELECT
  first_call = .TRUE.
  DEALLOCATE(cape,zcin2)
  RETURN
 ENDIF

 !Copy the 3D fields: t,q,p
 key%tri=0
 key%ttt=109

 !Initalize                                                                                                                                                                                        
 ph(geo%nlev+1,:,:)=ps(:,:)
   
!$omp parallel do private(i)
 DO i=geo%nlev,1,-1
    ph(i,:,:) = ah(i) + (bh(i) * ps(:,:))
    pf(i,:,:) = af(i) + (bf(i) * ps(:,:))
 ENDDO
!$omp end parallel do

 DO i=geo%nlev,1,-1
    key%lll = i
     
    IF ( input_is_ecmwf ) THEN
       key%ppp = 130
    ELSE
       key%ppp = 011
    ENDIF
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos == -1 ) THEN
       CALL print_gribkey('Missing:',key)
       CALL abort
    ELSE
       t(i,:,:) = allfld(:,:,key%pos)
    ENDIF

    IF ( input_is_ecmwf ) THEN
       key%ppp = 133
    ELSE
       key%ppp = 051
    ENDIF
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos == -1 ) THEN
       CALL print_gribkey('Missing:',key)
       CALL abort
    ELSE
       q(i,:,:) = allfld(:,:,key%pos)
    ENDIF
    
 ENDDO

 !These levels, NJKT1, NJKT2 are just to do the vertical loop over a
 !sub-set of levels for speed
 NJKT1=2
 NJKT2=2

 DO i=geo%nlev,1,-1
    psta(i)=af(i) + (bf(i) * 101325._JPRB)      !standard atm pressure
 ENDDO

 DO i=geo%nlev,2,-1
    IF(psta(i) > 350.E+2_JPRB)NJKT1=i
    IF(psta(i) >  60.E+2_JPRB)NJKT2=i
 ENDDO
 
!$omp parallel do private(i,ii,kk,jj,ZRPAP,ZQS,ZTHETES,ZDP,ZTEMP,ZDZ)
 DO jj=1,geo%nlat
    DO kk=1,geo%nlon
       DO i=geo%nlev-1,NJKT2,-1
           
          LLPAP(i,kk,jj)=( pf(i,kk,jj) > 80.E2_jprb ) 

          IF(LLPAP(i,kk,jj)) THEN
             ZRPAP =1.0_jprb/pf(i,kk,jj)
             ZQS = FOEEWM(t(i,kk,jj))*ZRPAP
             ZQS = MAX(1.E-8_jprb,ZQS)
             ZQS = ZQS/(1.0_jprb-RETV*ZQS) ! small correction
             ZTHETES=t(i,kk,jj)*(RATM*ZRPAP)**RKAPPA*&
                  &EXP( FOELDCP(t(i,kk,jj))*ZQS/t(i,kk,jj) )
             ZTHETAD(i,kk,jj)=1.0_JPRB/ZTHETES
          ENDIF
       ENDDO
       DO ii=geo%nlev-1,NJKT1,-1
          ZCAPE(ii,kk,jj)=0.0_JPRB
          ZCIN(ii,kk,jj) =0.0_JPRB
          IF (ph(geo%nlev+1,kk,jj)-ph(ii-1,kk,jj)<60.E2_JPRB) THEN 
             ZTMIX(kk,jj)=0.0_JPRB
             ZTHMIX(kk,jj)=0.0_JPRB
             ZQMIX(kk,jj)=0.0_JPRB
             ZPMIX(kk,jj)=0.0_JPRB
             DO i=ii+1,ii-1,-1
                IF(ZPMIX(kk,jj)<30.E2_JPRB) THEN
                   ZDP=ph(i+1,kk,jj)-ph(i,kk,jj)
                   ZPMIX(kk,jj)=ZPMIX(kk,jj)+ZDP
                   ZTHMIX(kk,jj)=ZTHMIX(kk,jj)+t(i,kk,jj)*ZDP*(RATM/pf(i,kk,jj))**RKAPPA
                   ZQMIX(kk,jj)=ZQMIX(kk,jj)+q(i,kk,jj)*ZDP
                ENDIF
             ENDDO
             ZDP=1.0_jprb/ZPMIX(kk,jj)
             ZQMIX(kk,jj)=ZQMIX(kk,jj)*ZDP
             ZPMIX(kk,jj)=ph(ii+2,kk,jj)-0.5_JPRB*ZPMIX(kk,jj)
             ZTHMIX(kk,jj)=ZTHMIX(kk,jj)*ZDP
             ZTMIX(kk,jj)=ZTHMIX(kk,jj)*(ZPMIX(kk,jj)/RATM)**RKAPPA
          ELSE
             ZQMIX(kk,jj)=q(ii,kk,jj)
             ZPMIX(kk,jj)=pf(ii,kk,jj)
             ZTMIX(kk,jj)=t(ii,kk,jj)
             ZTHMIX(kk,jj)=t(ii,kk,jj)*(RATM/ZPMIX(kk,jj))**RKAPPA
          ENDIF
          ZTHETEU(kk,jj)=ZTHMIX(kk,jj)*&
               &EXP( FOELDCP(ZTMIX(kk,jj))*ZQMIX(kk,jj)/ZTMIX(kk,jj) )
          LLZ(kk,jj)=(ph(geo%nlev+1,kk,jj)-ph(ii,kk,jj))<350.E2_JPRB
          DO i=ii,NJKT2,-1
             IF(LLPAP(i,kk,jj) .AND. LLZ(kk,jj)) THEN
                ZRPAP=1.0_jprb/pf(i,kk,jj)
                ZTEMP=ZTHETEU(kk,jj)*ZTHETAD(i,kk,jj)-1.0_jprb
                ZDZ=(ph(i+1,kk,jj)-ph(i,kk,jj))*ZRPAP*RD*t(i,kk,jj)*&
                     &(1.0_jprb+RETV*q(i,kk,jj))
                IF(ZTEMP > 0.0_JPRB)THEN
                   ZCAPE(ii,kk,jj)=ZCAPE(ii,kk,jj)+ZTEMP*ZDZ
                ELSEIF(ZTEMP<0.0_JPRB.AND.ZCAPE(ii,kk,jj)<100._JPRB) THEN
                   ZCIN(ii,kk,jj)=ZCIN(ii,kk,jj)+ZTEMP*ZDZ
                ENDIF
             ENDIF
          ENDDO
 ! choose maximum CAPE and CIN values
          IF(ZCAPE(ii,kk,jj)>cape(kk,jj)) THEN
            cape(kk,jj)=ZCAPE(ii,kk,jj)
          ENDIF
          IF(ZCIN(ii,kk,jj)>ZCIN2(kk,jj).AND.ZCIN(ii,kk,jj)<0.0_JPRB) THEN
             ZCIN2(kk,jj)=ZCIN(ii,kk,jj)
          ENDIF
       ENDDO
    ENDDO
 ENDDO
!$omp end parallel do

 first_call = .FALSE.
 SELECT CASE(ctype)
 CASE('CIN')
  allfld(:,:,par_ind)= -zcin2(:,:)
 CASE('CAPE')
  allfld(:,:,par_ind)=cape(:,:)
 END SELECT

 RETURN

END SUBROUTINE convec_ec

FUNCTION FOEDELTA(t) 
   USE glkind, ONLY : jprb
   USE konstants, ONLY : RTT => TZERO
   IMPLICIT NONE
   REAL(KIND=JPRB), INTENT(IN)      :: t
   REAL(KIND=JPRB) :: FOEDELTA
   FOEDELTA = MAX (0.0_JPRB,SIGN(1.0_jprb,t-rtt))
 END FUNCTION FOEDELTA

 FUNCTION FOELDCP(t)
   USE glkind, ONLY : jprb
   USE konstants, ONLY : RCPD
   IMPLICIT NONE
   REAL(KIND=JPRB), INTENT(IN)      :: t
   REAL(KIND=JPRB) :: RALVDCP,RALSDCP,RLSTT,RLVTT
   REAL(KIND=JPRB) :: R, RMV, RMD
   REAL(KIND=JPRB) :: FOELDCP, FOEDELTA
   R = 6.0221367E+23_JPRB * 1.380658E-23_JPRB
   RMV=18.0153_JPRB
   RMD=28.9644_JPRB
   RLVTT=2.5008E+6_JPRB
   RLSTT=2.8345E+6_JPRB

   RALVDCP=RLVTT/RCPD
   RALSDCP=RLSTT/RCPD

   FOELDCP=FOEDELTA(t)*RALVDCP + &
    & (1.0_jprb-FOEDELTA(t))*RALSDCP
 
 END FUNCTION FOELDCP

 FUNCTION FOEALFA(t)

! FOEALFA is calculated to distinguish the three cases:

!                       FOEALFA=1            water phase
!                       FOEALFA=0            ice phase
!                       0 < FOEALFA < 1      mixed phase

 USE glkind, ONLY : jprb
 USE konstants, ONLY : RTT => TZERO
 IMPLICIT NONE
 REAL(KIND=JPRB),INTENT(IN)      :: t
 REAL(KIND=JPRB) :: FOEALFA, RTICE, RTWAT, RTWAT_RTICE_R

 RTICE=RTT-23._JPRB
 RTWAT=RTT
 RTWAT_RTICE_R=1.0_JPRB/(RTWAT-RTICE)

 FOEALFA = MIN(1.0_JPRB,((MAX(RTICE,MIN(RTWAT,t))-RTICE)&
 &*RTWAT_RTICE_R)**2)

 END FUNCTION FOEALFA

 FUNCTION FOEEWM(t)
!     Pressure of water vapour at saturation
 USE glkind, ONLY : jprb
 USE konstants,        ONLY : gravit,rair, R, RMV, RV, RMD, &
                              & RD, RTT=>TZERO
 IMPLICIT NONE
 REAL(KIND=JPRB) :: FOEEWM,FOEALFA,R2ES, R3LES, R4LES, R3IES, R4IES
 REAL(KIND=JPRB), INTENT(IN)      :: t  

 R2ES=611.21_JPRB*RD/RV
 R3LES=17.502_JPRB
 R4LES=32.19_JPRB
 R3IES=22.587_JPRB
 R4IES=-0.7_JPRB
 
 FOEEWM = R2ES *&
     &(FOEALFA(t)*EXP(R3LES*(t-RTT)/(t-R4LES))+&
  &(1.0_JPRB-FOEALFA(t))*EXP(R3IES*(t-RTT)/(t-R4IES)))

 END FUNCTION FOEEWM
