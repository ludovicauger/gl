SUBROUTINE INV_REFL1DSTAT(KDLEN,KDBDY,KLEN,KHORIZ,KDCOUNT,KCOUNT,&
 & KPNLV,PTF5,PQF5,PREFL2D,PGEOPF5,PPRESF5,KDPP)

! SUBROUTINE INVERSION_REFL1D contains baysian inversion of reflectivities 
! by using model profiles in the neighboring of the obervation
! Eric Wattrelot 10/12/2006 

USE PARKIND1 , ONLY : JPIM,  JPRB
USE YOMCST   , ONLY : RG
USE YOMDIMV  , ONLY : NFLEVG
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMANCS  , ONLY : RMDI ! 180/PI
USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KDLEN,KDBDY,KLEN,KDCOUNT,KHORIZ
INTEGER(KIND=JPIM),INTENT(IN) :: KDPP
INTEGER(KIND=JPIM),INTENT(IN),DIMENSION(KLEN) :: KCOUNT
INTEGER(KIND=JPIM),INTENT(IN),DIMENSION(KDLEN,KDBDY) :: KPNLV

REAL(KIND=JPRB),INTENT(IN),   DIMENSION(KDLEN,1:NFLEVG,KHORIZ)     :: PTF5,PQF5
REAL(KIND=JPRB),INTENT(INOUT),DIMENSION(KDLEN,KDCOUNT,KDPP,KHORIZ) :: PREFL2D

REAL(KIND=JPRB),              DIMENSION(KDLEN,KDCOUNT,KHORIZ)      :: ZHU
REAL(KIND=JPRB),              DIMENSION(KDLEN,KDCOUNT) :: ZREHU, PPRESPIX, ZREFRETR
REAL(KIND=JPRB),INTENT(IN),   DIMENSION(KDLEN,NFLEVG,KHORIZ)       :: PGEOPF5, PPRESF5
REAL(KIND=JPRB)               :: ZHOOK_HANDLE
REAL(KIND=JPRB)               :: ZXSIG, ZEXP, ZDENOM, ZZCOEF, ZZCOEFINTP
REAL(KIND=JPRB)               :: ZDIFF

INTEGER(KIND=JPIM) :: JLEN,JCOUNT,JJCOUNT,JK,JPROF !,JI  
INTEGER(KIND=JPIM) :: IBODY, IIBODY, ICOMT 

#include "openmp_obs.h"
IF (LHOOK) CALL DR_HOOK('INV_REFL1DSTAT',0,ZHOOK_HANDLE)

!*********************************************************
! 0. Initialization                                      *
!*********************************************************

ZREHU(:,:)=0._JPRB 
ZREFRETR(:,:)=0._JPRB
!SATBODY(:,MDB_Q_1DV_AT_RADAR_BODY)=0._JPRB
ZXSIG = 0.2_JPRB

!********************************************************
!  Inversion of reflectivities                          *
!********************************************************

DO JLEN=1,KLEN ! loop over obs columns
   IF (KCOUNT(JLEN)==0) THEN 
     WRITE(NULOUT,*)">>> INV_REFLECTIVITES: KCOUNT vaut zero",KCOUNT(JLEN), JLEN
     CYCLE
   ENDIF
   ICOMT=0
   DO JCOUNT=1,KCOUNT(JLEN) ! loop over elevations
          
      IBODY = MLNKH2B(JLEN)+ KPNLV(JLEN,JCOUNT) -1
! adding some condition on negative observation and simulation
!PRINT*,'REFLECTIVITE OBS=',ROBODY(IBODY,MDBVAR)
! replace line below by following line
!      IF (ROBODY(IBODY,MDBVAR) <= 0._JPRB) THEN 
! almost above: IF (SATBODY(IBODY,MDB_FLGDYN_AT_RADAR_BODY) < 1) THEN
        IF (SATBODY(IBODY,MDB_FLGDYN_AT_RADAR_BODY) == 0) THEN
!         ROBODY(IBODY,MDBVAR) = 0._JPRB
!         IF  (PREFL2D(JLEN,JCOUNT,1,1) == 0._JPRB) THEN ! no pseudo-observation if 
!!!!!!!!! comparaison prefl2D and mdbvar = threshold
!        IF (PREFL2D(JLEN,JCOUNT,1,1) <= ROBODY(IBODY,MDBVAR)) THEN ! no pseudo...
         IF (PREFL2D(JLEN,JCOUNT,1,1) <= 0) THEN ! no pseudo...  ! Ridal: Changed the lower limit of simulated refl. 
!            rain neither in observation nor model
!            ROBODY(IBODY,MDBVAR) = 0._JPRB
            ICOMT=ICOMT+1
         ENDIF
      ENDIF
   ENDDO
IF(ICOMT==KCOUNT(JLEN)) THEN
    DO JCOUNT=1,KCOUNT(JLEN) ! loop over elevations
          
      IBODY = MLNKH2B(JLEN)+ KPNLV(JLEN,JCOUNT) -1
! adding some condition on negative observation and simulation
!      IF (ROBODY(IBODY,MDBVAR) <= 0._JPRB) THEN 
       IF (SATBODY(IBODY,MDB_FLGDYN_AT_RADAR_BODY) == 0) THEN
             ZREHU(JLEN,JCOUNT) = RMDI
             ROBODY(IBODY+1,MDBVAR) = RMDI
             SATBODY(IBODY,MDB_Q1_AT_RADAR_BODY) = RMDI ! 
      ENDIF
   ENDDO
  
ENDIF


ZDIFF=0._JPRB

   DO JCOUNT=1,KCOUNT(JLEN) ! loop over elevations

     IBODY = MLNKH2B(JLEN)+ KPNLV(JLEN,JCOUNT) -1

      IF (ZREHU(JLEN,JCOUNT) == RMDI) CYCLE
      IF ( (ROBODY(IBODY,MDBPRL) < 3600._JPRB) .AND. &
  &         (  ROBODY(IBODY,MDBVAR) < 0._JPRB).AND.  &
  &         (SATBODY(IBODY,MDB_FLGDYN_AT_RADAR_BODY) > 0) ) THEN
!  &         ( ROBODY(IBODY,MDBVAR) > 0._JPRB) )THEN
              ZREHU(JLEN,JCOUNT) = RMDI
              ROBODY(IBODY+1,MDBVAR) = RMDI
              SATBODY(IBODY,MDB_Q1_AT_RADAR_BODY) = RMDI
          CYCLE
      ELSEIF ( (ROBODY(IBODY,MDBPRL) > 3600._JPRB) .AND. &
  &           ( SATHDR(JLEN,MDB_IDENT_AT_RADAR_STATION) == 7108 &
  &        .OR. SATHDR(JLEN,MDB_IDENT_AT_RADAR_STATION) == 7510 &
  &        .OR. SATHDR(JLEN,MDB_IDENT_AT_RADAR_STATION) == 7436 &
  &        .OR. SATHDR(JLEN,MDB_IDENT_AT_RADAR_STATION) == 7569 &
  &        .OR. SATHDR(JLEN,MDB_IDENT_AT_RADAR_STATION) == 7645 &
  &        .OR. SATHDR(JLEN,MDB_IDENT_AT_RADAR_STATION) == 7745 &
  &        .OR. SATHDR(JLEN,MDB_IDENT_AT_RADAR_STATION) == 7671 &
  &        .OR. SATHDR(JLEN,MDB_IDENT_AT_RADAR_STATION) == 7774 ) &
  &        .AND. (ROBODY(IBODY,MDBVAR) < 0._JPRB) &
  &        .AND. (SATBODY(IBODY,MDB_FLGDYN_AT_RADAR_BODY) > 0) ) THEN
               ZREHU(JLEN,JCOUNT) = RMDI
               ROBODY(IBODY+1,MDBVAR) = RMDI
               SATBODY(IBODY,MDB_Q1_AT_RADAR_BODY) = RMDI
           CYCLE
       ELSEIF ( (ROBODY(IBODY,MDBPRL) > 3600._JPRB) &
  &        .AND. (ROBODY(IBODY,MDBVAR) < 0._JPRB) &
  &        .AND. (SATBODY(IBODY,MDB_FLGDYN_AT_RADAR_BODY) > 0) ) THEN
                ZREHU(JLEN,JCOUNT) = RMDI
               ROBODY(IBODY+1,MDBVAR) = RMDI
               SATBODY(IBODY,MDB_Q1_AT_RADAR_BODY) = RMDI
       CYCLE
      ENDIF
      IF (ROBODY(IBODY,MDBPRL)<(PGEOPF5(JLEN,NFLEVG,1)/RG).OR.&
                   & ROBODY(IBODY,MDBPRL)>(PGEOPF5(JLEN,1,1)/RG)) THEN
               ZREHU(JLEN,JCOUNT) = RMDI
               ROBODY(IBODY+1,MDBVAR) = RMDI
               SATBODY(IBODY,MDB_Q1_AT_RADAR_BODY) = RMDI !
               CYCLE
      ENDIF
      ZDENOM = 0._JPRB

        DO JPROF=1,KHORIZ ! loop over model profiles

!         IF (JLEN==1) THEN
!              DO JI=1,NFLEVG,5
!                WRITE(NULOUT,*)"PGEOPF5(1,",JI,JPROF,")",PGEOPF5(JLEN,JI,JPROF)
!                WRITE(NULOUT,*)"ROBODY(MDBPRL)",ROBODY(IBODY,MDBPRL)
!              ENDDO
!         ENDIF
                  ! interpolation on the altitude of each elevation
                  IF (ROBODY(IBODY,MDBPRL)>=(PGEOPF5(JLEN,NFLEVG,JPROF)/RG).AND.&
                  & ROBODY(IBODY,MDBPRL)<(PGEOPF5(JLEN,10,JPROF)/RG)) THEN
                     JK = COUNT((PGEOPF5(JLEN,:,JPROF)/RG)<ROBODY(IBODY,MDBPRL))
!                     WRITE(NULOUT,*)"la valeur de JK est",JK
                     IF (PGEOPF5(JLEN,NFLEVG-JK,JPROF)/=PGEOPF5(JLEN,NFLEVG-JK+1,JPROF))& 
                       & THEN
                       ZZCOEF = (ROBODY(IBODY,MDBPRL)-PGEOPF5(JLEN,NFLEVG-JK+1,JPROF)/RG)/&
                       & (PGEOPF5(JLEN,NFLEVG-JK,JPROF)/RG-PGEOPF5(JLEN,NFLEVG-JK+1,JPROF)/RG)
                     ELSE 
                       ZZCOEF = 1.0_JPRB
                     ENDIF
                     IF (JK<NFLEVG) THEN
                       IF (PQF5(JLEN,NFLEVG-JK+1,JPROF) /= RMDI .AND. &
&                          PQF5(JLEN,NFLEVG-JK,JPROF) /= RMDI) THEN
                       ZHU(JLEN,JCOUNT,JPROF) = (1.0_JPRB - ZZCOEF)*PQF5(JLEN,NFLEVG-JK+1,JPROF)&
                      & + ZZCOEF*PQF5(JLEN,NFLEVG-JK,JPROF)
                       ELSE 
                       ZHU(JLEN,JCOUNT,JPROF) = RMDI
                       CYCLE
                       ENDIF
                     ELSE
                     ZHU(JLEN,JCOUNT,JPROF) = RMDI
                     CYCLE
                     ENDIF
                  ELSE
!                  ZHU(JLEN,JCOUNT,JPROF) = PQF5(JLEN,NFLEVG,JPROF)
                   ZHU(JLEN,JCOUNT,JPROF) = RMDI
                   CYCLE
                  ENDIF
                  ZEXP = 0._JPRB
                  ICOMT = 0
                  DO JJCOUNT=1,KCOUNT(JLEN) ! loop for zexp
                     IIBODY = MLNKH2B(JLEN)+ KPNLV(JLEN,JJCOUNT)-1
                     IF (ROBODY(IIBODY,MDBVAR)/=RMDI .AND. PREFL2D(JLEN,JJCOUNT,1,JPROF)/=RMDI) THEN
                     ICOMT = ICOMT + 1
                     IF (SATBODY(IIBODY,MDB_FLGDYN_AT_RADAR_BODY) == 0 &
!&                   .AND. PREFL2D(JLEN,JJCOUNT,1,JPROF) < ROBODY(IIBODY,MDBVAR)) THEN
&                   .AND. PREFL2D(JLEN,JJCOUNT,1,JPROF) < 0) THEN             ! Ridal: Changed the lower limit
                        PREFL2D(JLEN,JJCOUNT,1,JPROF) = ROBODY(IIBODY,MDBVAR) ! comparison to threshold...
! ... because we don't have information below
                     ENDIF
                     ZEXP = ZEXP + (ROBODY(IIBODY,MDBVAR)-&
                            & PREFL2D(JLEN,JJCOUNT,1,JPROF))**2
                     ENDIF
                  ENDDO ! loop for zexp

                    IF (ICOMT/=0) THEN
                            ZEXP = ZEXP/ZXSIG**2/ICOMT
                            ZEXP = EXP(-0.5_JPRB*ZEXP)
                            IF ((ZHU(JLEN,JCOUNT,JPROF)/=RMDI) .AND.(ZREHU(JLEN,JCOUNT)/=RMDI)) THEN
                               ZREHU(JLEN,JCOUNT)= ZREHU(JLEN,JCOUNT) + &
                               & ZHU(JLEN,JCOUNT,JPROF)*ZEXP
                               ZREFRETR(JLEN,JCOUNT)=ZREFRETR(JLEN,JCOUNT) + &
                             & PREFL2D(JLEN,JCOUNT,1,JPROF)*ZEXP
!                               SATBODY(IBODY,MDB_Q_1DV_AT_RADAR_BODY)= &
!                                    SATBODY(IBODY,MDB_Q_1DV_AT_RADAR_BODY) + &
!                                    PREFL2D(JLEN,JCOUNT,1,JPROF)*ZEXP
                               ZDENOM = ZDENOM + ZEXP
                            ENDIF
                    ENDIF

        ENDDO ! loop over model profiles
! une fois sorti des profiles voisins on norme 
     IF (ZDENOM>TINY(1._JPRB) .AND. ZREHU(JLEN,JCOUNT)/= RMDI .AND. &
&              PREFL2D(JLEN,JCOUNT,1,1)/=RMDI) THEN
               ZREHU(JLEN,JCOUNT) = ZREHU(JLEN,JCOUNT)/ZDENOM
               SATBODY(IBODY,MDB_Q1_AT_RADAR_BODY) = ZREHU(JLEN,JCOUNT)
               ROBODY(IBODY+1,MDBVAR) = ZREHU(JLEN,JCOUNT)
!               SATBODY(IBODY,MDB_Q1_AT_RADAR_BODY)=SATBODY(IBODY,MDB_Q1_AT_RADAR_BODY)/ZDENOM
               SATBODY(IBODY,MDB_Q_1DV_AT_RADAR_BODY)= ZREFRETR(JLEN,JCOUNT)/ZDENOM
!               SATBODY(IBODY,MDB_Q_1DV_AT_RADAR_BODY)= &
!                  &     SATBODY(IBODY,MDB_Q_1DV_AT_RADAR_BODY)/ZDENOM
               ZDIFF=ZDIFF+(ROBODY(IBODY,MDBVAR)-SATBODY(IBODY,MDB_Q_1DV_AT_RADAR_BODY))* &
          &                (ROBODY(IBODY,MDBVAR)-SATBODY(IBODY,MDB_Q_1DV_AT_RADAR_BODY))
     ELSE                     
               ZREHU(JLEN,JCOUNT)= RMDI ! pas de solution
               ROBODY(IBODY+1,MDBVAR) = RMDI ! pas de solution car ma norme est nulle
               SATBODY(IBODY,MDB_Q1_AT_RADAR_BODY) = RMDI
               SATBODY(IBODY,MDB_Q_1DV_AT_RADAR_BODY) = RMDI
!               ZDIFF=RMDI
     ENDIF

! below interpolation of the pression level on altitude of the observation
         IF (ROBODY(IBODY,MDBPRL)>=(PGEOPF5(JLEN,NFLEVG,1)/RG).AND.&
                   & ROBODY(IBODY,MDBPRL)<=(PGEOPF5(JLEN,1,1)/RG)) THEN

                     JK = COUNT((PGEOPF5(JLEN,:,1)/RG)<=ROBODY(IBODY,MDBPRL))

                     ZZCOEFINTP = (ROBODY(IBODY,MDBPRL)-PGEOPF5(JLEN,NFLEVG-JK+1,1)/RG)/ &
              &      (PGEOPF5(JLEN,NFLEVG-JK,1)/RG-PGEOPF5(JLEN,NFLEVG-JK+1,1)/RG) 
                     PPRESPIX(JLEN,JCOUNT)=LOG(PPRESF5(JLEN,NFLEVG-JK+1,1))+&
              &      (LOG(PPRESF5(JLEN,NFLEVG-JK,1))-LOG(PPRESF5(JLEN,NFLEVG-JK+1,1)))* &
              &      ZZCOEFINTP 

                     ROBODY(IBODY+1,MDBPPP)=EXP(PPRESPIX(JLEN,JCOUNT))

!                     WRITE(NULOUT,*)"ROBODY(MDBVNM) de IBODY+1,pres(pix),jk,pres(jk)",ROBODY(IBODY+1,MDBVNM)&
!                  & ,ROBODY(IBODY+1,MDBPPP),JK,PPRESF5(JLEN,NFLEVG-JK+1,1),ZZCOEFINTP,& 
!&                    (LOG(PPRESF5(JLEN,NFLEVG-JK,1))-LOG(PPRESF5(JLEN,NFLEVG-JK+1,1)))
         ELSE 
           CYCLE
         ENDIF
   ENDDO ! loop over elevations

DO JCOUNT=1,KCOUNT(JLEN) ! loop over elevations

   IBODY = MLNKH2B(JLEN)+ KPNLV(JLEN,JCOUNT) -1
   IF(COUNT(ZREHU(JLEN,1:KCOUNT(JLEN))/= RMDI)/=0) THEN
!      SATBODY(IBODY,MDB_Q_1DV_AT_RADAR_BODY)=ZDIFF/COUNT(ZREHU(JLEN,1:KCOUNT(JLEN))/= RMDI)
        IF (((ZDIFF/COUNT(ZREHU(JLEN,1:KCOUNT(JLEN))/= RMDI))>40.0_JPRB) &
        & .OR. ZREHU(JLEN,JCOUNT)<=0._JPRB &
        & .OR. ZREHU(JLEN,JCOUNT)>120._JPRB) THEN
         ZREHU(JLEN,JCOUNT)= RMDI ! pas de solution
         ROBODY(IBODY+1,MDBVAR) = RMDI !
         SATBODY(IBODY,MDB_Q1_AT_RADAR_BODY) = RMDI
!WRITE(NULOUT,*) "INV 1D, LATLON",ROBHDR(JLEN,MDBLAT),ROBHDR(JLEN,MDBLON), &
!SATBODY(IBODY,MDB_Q_1DV_AT_RADAR_BODY),ROBODY(IBODY,MDBVAR)
        ENDIF
!   ELSE
!      SATBODY(IBODY,MDB_Q_1DV_AT_RADAR_BODY)=RMDI
   ENDIF
ENDDO


WRITE(NULOUT,*)" L IDENTIFICATION DU RADAR EST LA SUIVANTE",SATHDR(JLEN,MDB_IDENT_AT_RADAR_STATION)
ENDDO ! loop over obs columns
IF (LHOOK) CALL DR_HOOK('INV_REFL1DSTAT',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE INV_REFL1DSTAT
