SUBROUTINE cape_ec(cape_ind,nreadkey,readkey,geo,af,bf,ah,bh,allfld)

 ! 
 ! Calculate CAPE
 ! 
 ! ECMWF method, June 10 2016
 !

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : soft_check_key,print_gribkey
 USE konstants,        ONLY : gravit,rair, R, RMV, RV, RMD, &
                              & RD, RETV, RATM, RCPD, RKAPPA
 USE namelist_control, ONLY : printlev
 IMPLICIT NONE

 ! Input
 INTEGER(KIND=JPIM),                                          INTENT(IN   ) :: cape_ind
 INTEGER(KIND=JPIM),                                          INTENT(IN   ) :: nreadkey
 TYPE(gribkey),                                               INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),                                              INTENT(IN   ) :: geo
 REAL(KIND=JPRB),DIMENSION(geo%nlev),                         INTENT(IN   ) :: af,bf,ah,bh
 REAL(KIND=JPRB),TARGET,DIMENSION(geo%nlon,geo%nlat,nreadkey),INTENT(INOUT) :: allfld

 ! Local
 INTEGER(KIND=JPIM)                                     :: i,ii,jj,kk,ps_ind
 INTEGER(KIND=JPIM)                                     :: NJKT1,NJKT2
 REAL(KIND=JPRB), DIMENSION(geo%nlon,geo%nlat)          :: ps, ZTMIX,ZTHMIX,ZQMIX,ZPMIX,ZTHETEU,ZCIN2
 REAL(KIND=JPRB), DIMENSION(geo%nlon,geo%nlat,geo%nlev) :: t,q,pf,ZCAPE,ZCIN,ZTHETAD
 REAL(KIND=JPRB), DIMENSION(geo%nlon,geo%nlat,geo%nlev+1) :: ph
 REAL(KIND=JPRB), DIMENSION(geo%nlev)                   :: psta
 REAL(KIND=JPRB)                                        :: qsat,ZRPAP,ZQS,ZTHETES,ZDP,ZTEMP,level1,level2
 REAL(KIND=JPRB)                                        :: ZDZ,FOEDELTA,FOELDCP,FOEALFA,FOEEWM 
 LOGICAL,DIMENSION(geo%nlon,geo%nlat,geo%nlev)          :: LLPAP
 LOGICAL,DIMENSION(geo%nlon,geo%nlat)                   :: LLZ
 LOGICAL                                                :: input_is_ecmwf
 TYPE(gribkey)                                          :: key


 
 ! Find ps
 input_is_ecmwf =.FALSE.
 ps_ind=-1
 key%ppp = 001
 key%lll = 000
 key%ttt = 105
 key%tri = 000
 CALL soft_check_key(key,readkey,nreadkey)
 IF ( key%pos == -1 ) THEN
    key%ppp = 152
    key%lll = 001
    key%ttt = 109
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos == -1 ) THEN
      WRITE(6,*)'Could not find PS'
      CALL abort
    ENDIF
    input_is_ecmwf = .TRUE.
 ENDIF

 ps(:,:) = allfld(:,:,key%pos)
 IF ( MAXVAL(ps) < 100._jprb ) ps = EXP(ps)


 !Copy the 3D fields: t,q,p
    key%ttt=109

    !Initalize                                                                                                                                                                                        
    ph(:,:,geo%nlev+1)=ps(:,:)
    allfld(:,:,cape_ind)=0._JPRB
    ZCIN2(:,:)=0._JPRB

    DO i=geo%nlev,1,-1

           ph(:,:,i) = ah(i) + (bh(i) * ps(:,:))
           pf(:,:,i) = af(i) + (bf(i) * ps(:,:))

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
            t(:,:,i) = allfld(:,:,key%pos)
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
            q(:,:,i) = allfld(:,:,key%pos)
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
   
    DO i=geo%nlev-1,NJKT2,-1
     DO jj=1,geo%nlat
      DO kk=1,geo%nlon
           
       LLPAP(kk,jj,i)=( pf(kk,jj,i) > 80.E2_jprb ) 

       IF(LLPAP(kk,jj,i)) THEN
          ZRPAP =1.0_jprb/pf(kk,jj,i)
          ZQS = FOEEWM(t(kk,jj,i))*ZRPAP
          ZQS = MAX(1.E-8_jprb,ZQS)
          ZQS = ZQS/(1.0_jprb-RETV*ZQS) ! small correction
          ZTHETES=t(kk,jj,i)*(RATM*ZRPAP)**RKAPPA*&
                 &EXP( FOELDCP(t(kk,jj,i))*ZQS/t(kk,jj,i) )
          ZTHETAD(kk,jj,i)=1.0_JPRB/ZTHETES
       ENDIF
      ENDDO
     ENDDO
    ENDDO     
      

  DO ii=geo%nlev-1,NJKT1,-1
    DO jj=1,geo%nlat
     DO kk=1,geo%nlon
        ZCAPE(kk,jj,ii)=0.0_JPRB
        ZCIN(kk,jj,ii) =0.0_JPRB
        IF (ph(kk,jj,geo%nlev+1)-ph(kk,jj,ii-1)<60.E2_JPRB) THEN 
         ZTMIX(kk,jj)=0.0_JPRB
         ZTHMIX(kk,jj)=0.0_JPRB
         ZQMIX(kk,jj)=0.0_JPRB
         ZPMIX(kk,jj)=0.0_JPRB
         DO i=ii+1,ii-1,-1
          IF(ZPMIX(kk,jj)<30.E2_JPRB) THEN
           ZDP=ph(kk,jj,i+1)-ph(kk,jj,i)
           ZPMIX(kk,jj)=ZPMIX(kk,jj)+ZDP
           ZTHMIX(kk,jj)=ZTHMIX(kk,jj)+t(kk,jj,i)*ZDP*(RATM/pf(kk,jj,i))**RKAPPA
           ZQMIX(kk,jj)=ZQMIX(kk,jj)+q(kk,jj,i)*ZDP
          ENDIF
         ENDDO
         ZDP=1.0_jprb/ZPMIX(kk,jj)
         ZQMIX(kk,jj)=ZQMIX(kk,jj)*ZDP
         ZPMIX(kk,jj)=ph(kk,jj,ii+2)-0.5_JPRB*ZPMIX(kk,jj)
         ZTHMIX(kk,jj)=ZTHMIX(kk,jj)*ZDP
         ZTMIX(kk,jj)=ZTHMIX(kk,jj)*(ZPMIX(kk,jj)/RATM)**RKAPPA
        ELSE
         ZQMIX(kk,jj)=q(kk,jj,ii)
         ZPMIX(kk,jj)=pf(kk,jj,ii)
         ZTMIX(kk,jj)=t(kk,jj,ii)
         ZTHMIX(kk,jj)=t(kk,jj,ii)*(RATM/ZPMIX(kk,jj))**RKAPPA
        ENDIF
        ZTHETEU(kk,jj)=ZTHMIX(kk,jj)*&
            &EXP( FOELDCP(ZTMIX(kk,jj))*ZQMIX(kk,jj)/ZTMIX(kk,jj) )
        LLZ(kk,jj)=(ph(kk,jj,geo%nlev+1)-ph(kk,jj,ii))<350.E2_JPRB
       ENDDO
    ENDDO
    DO i=ii,NJKT2,-1
     DO jj=1,geo%nlat
      DO kk=1,geo%nlon
       IF(LLPAP(kk,jj,i) .AND. LLZ(kk,jj)) THEN
          ZRPAP=1.0_jprb/pf(kk,jj,i)
          ZTEMP=ZTHETEU(kk,jj)*ZTHETAD(kk,jj,i)-1.0_jprb
          ZDZ=(ph(kk,jj,i+1)-ph(kk,jj,i))*ZRPAP*RD*t(kk,jj,i)*&
             &(1.0_jprb+RETV*q(kk,jj,i))
          IF(ZTEMP > 0.0_JPRB)THEN
            ZCAPE(kk,jj,ii)=ZCAPE(kk,jj,ii)+ZTEMP*ZDZ
          ELSEIF(ZTEMP<0.0_JPRB.AND.ZCAPE(kk,jj,ii)<100._JPRB) THEN
            ZCIN(kk,jj,ii)=ZCIN(kk,jj,ii)+ZTEMP*ZDZ
          ENDIF
       ENDIF
      ENDDO
     ENDDO
    ENDDO

 ENDDO

         ! chose maximum CAPE and CIN values
!JDEP(:)=KLEV-1
  DO i=geo%nlev-1,NJKT1,-1
    DO jj=1,geo%nlat
     DO kk=1,geo%nlon
      IF(ZCAPE(kk,jj,i)>allfld(kk,jj,cape_ind)) THEN
       allfld(kk,jj,cape_ind)=ZCAPE(kk,jj,i)
      ENDIF
      IF(ZCIN(kk,jj,i)>ZCIN2(kk,jj).AND.ZCIN(kk,jj,i)<0.0_JPRB) THEN
       ZCIN2(kk,jj)=ZCIN(kk,jj,i)
     ENDIF
     ENDDO
    ENDDO
  ENDDO

!  DO jj=1,geo%nlat
!   DO kk=1,geo%nlon
! ! JKK=JDEP(JL)
!   allfld(kk,jj,cin_ind)=-ZCIN2(kk,jj)
!   ENDDO
!  ENDDO

END SUBROUTINE cape_ec

 FUNCTION FOEDELTA(t) 
   USE glkind, ONLY : jprb
   IMPLICIT NONE
   REAL(KIND=JPRB), INTENT(IN)      :: t
   REAL(KIND=JPRB) :: FOEDELTA
   FOEDELTA = MAX (0.0_JPRB,SIGN(1.0_jprb,t-273.16_jprb))
 END FUNCTION FOEDELTA

 FUNCTION FOELDCP(t)
   USE glkind, ONLY : jprb
   IMPLICIT NONE
   REAL(KIND=JPRB), INTENT(IN)      :: t
   REAL(KIND=JPRB) :: RALVDCP,RALSDCP,RLSTT,RCPD,RLVTT
   REAL(KIND=JPRB) :: R, RMV, RV, RMD, RD, RETV, RATM   
   REAL(KIND=JPRB) :: FOELDCP, FOEDELTA
   R = 6.0221367E+23_JPRB * 1.380658E-23_JPRB
   RMV=18.0153_JPRB
   RV=1000._JPRB*R/RMV
   RMD=28.9644_JPRB
   RD=1000._JPRB*R/RMD
   RETV=RV/RD-1.0_JPRB
   RATM=100000._JPRB
   RCPD=3.5_JPRB*RD   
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
 IMPLICIT NONE
 REAL(KIND=JPRB),INTENT(IN)      :: t
 REAL(KIND=JPRB) :: FOEALFA, RTICE, RTWAT, RTWAT_RTICE_R
 REAL(KIND=JPRB) :: RTT

 RTT=273.16_jprb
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
                              & RD, RETV, RATM, RCPD, RKAPPA
 IMPLICIT NONE
 REAL(KIND=JPRB) :: FOEEWM,FOEALFA,R2ES, R3LES, R4LES, R3IES, R4IES
 REAL(KIND=JPRB) :: RTT
 REAL(KIND=JPRB), INTENT(IN)      :: t  

 R2ES=611.21_JPRB*RD/RV
 R3LES=17.502_JPRB
 R4LES=32.19_JPRB
 R3IES=22.587_JPRB
 R4IES=-0.7_JPRB
 
 RTT=273.16

 FOEEWM = R2ES *&
     &(FOEALFA(t)*EXP(R3LES*(t-RTT)/(t-R4LES))+&
  &(1.0_JPRB-FOEALFA(t))*EXP(R3IES*(t-RTT)/(t-R4IES)))

 END FUNCTION FOEEWM

