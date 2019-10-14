SUBROUTINE INV_REFL1DSTAT(KFLEVG,ROBODY,SATHDR,SATBODY, &
                        & KDLEN,KDBDY,KLEN,KHORIZ,KDCOUNT,KCOUNT,&
 & KPNLV,PTF5,PQF5,PREFL2D,PGEOPF5,PPRESF5)

! SUBROUTINE INVERSION_REFL1D contains baysian inversion of reflectivities 
! by using model profiles in the neighboring of the obervation
! Eric Wattrelot 10/12/2006 
! O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE PARKIND1 , ONLY : JPIM,  JPRB
USE YOMCST   , ONLY : RG
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMANCS  , ONLY : RMDI ! 180/PI
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KFLEVG
TYPE(IFS_DBASE_VIEW), INTENT(INOUT) :: ROBODY,SATHDR,SATBODY 
INTEGER(KIND=JPIM),INTENT(IN) :: KDLEN,KDBDY,KLEN,KDCOUNT,KHORIZ
INTEGER(KIND=JPIM),INTENT(IN),DIMENSION(KLEN) :: KCOUNT
INTEGER(KIND=JPIM),INTENT(IN),DIMENSION(KDLEN,KDBDY) :: KPNLV
REAL(KIND=JPRB),INTENT(IN),   DIMENSION(KDLEN,1:KFLEVG,KHORIZ)  :: PTF5,PQF5
REAL(KIND=JPRB),INTENT(INOUT),DIMENSION(KDLEN,KDCOUNT,KHORIZ)   :: PREFL2D
REAL(KIND=JPRB),INTENT(IN),   DIMENSION(KDLEN,KFLEVG,KHORIZ)    :: PGEOPF5, PPRESF5

REAL(KIND=JPRB),              DIMENSION(KDLEN,KDCOUNT,KHORIZ)      :: ZHU
REAL(KIND=JPRB),              DIMENSION(KDLEN,KDCOUNT) :: ZREHU, PPRESPIX, ZREFRETR
REAL(KIND=JPRB)               :: ZHOOK_HANDLE
REAL(KIND=JPRB)               :: ZXSIG, ZEXP, ZDENOM, ZZCOEF, ZZCOEFINTP
REAL(KIND=JPRB)               :: ZDIFF

INTEGER(KIND=JPIM) :: JLEN,JCOUNT,JJCOUNT,JK,JPROF !,JI  
INTEGER(KIND=JPIM) :: IBODY, IIBODY, ICOMT 
INTEGER(KIND=JPIM) :: IDX_Q_1

IF (LHOOK) CALL DR_HOOK('INV_REFL1DSTAT',0,ZHOOK_HANDLE)

!*********************************************************
! 0. Initialization                                      *
!*********************************************************

ZREHU(:,:)=0._JPRB 
ZREFRETR(:,:)=0._JPRB
!SATBODY%RADAR_BODY%Q_1DV(:)=0._JPRB
ZXSIG = 5._JPRB
IDX_Q_1 = SATBODY%GET_COLUMN_INDEX("q_1@radar_body")

!  Inversion of reflectivities                          *
!********************************************************

DO JLEN=1,KLEN ! loop over obs columns
   IF (KCOUNT(JLEN)==0) THEN 
     WRITE(NULOUT,*)">>> INV_REFLECTIVITES: KCOUNT vaut zero",KCOUNT(JLEN), JLEN
     CYCLE
   ENDIF
   ICOMT=0
   DO JCOUNT=1,KCOUNT(JLEN) ! loop over elevations
          
      IBODY = ROBODY%REPORT_START_ROW(JLEN)+ KPNLV(JLEN,JCOUNT) -1
! adding some condition on negative observation and simulation
!PRINT*,'REFLECTIVITE OBS=',ROBODY%BODY%OBSVALUE(IBODY)
! replace line below by following line
!      IF (ROBODY%BODY%OBSVALUE(IBODY) <= 0._JPRB) THEN 
! almost above: IF (SATBODY%RADAR_BODY%FLGDYN(IBODY) < 1) THEN
        IF (SATBODY%RADAR_BODY%FLGDYN(IBODY) == 0) THEN
!         ROBODY%BODY%OBSVALUE(IBODY) = 0._JPRB
!         IF  (PREFL2D(JLEN,JCOUNT,1) == 0._JPRB) THEN ! no pseudo-observation if
!!!!!!!!! comparaison prefl2D and mdbvar = threshold
!        IF (PREFL2D(JLEN,JCOUNT,1) <= ROBODY%BODY%OBSVALUE(IBODY)) THEN ! no pseudo...
         IF (PREFL2D(JLEN,JCOUNT,1) <= ROBODY%BODY%OBSVALUE(IBODY)) THEN ! no pseudo...
!            rain neither in observation nor model
!            ROBODY%BODY%OBSVALUE(IBODY) = 0._JPRB
            ICOMT=ICOMT+1
         ENDIF
      ENDIF
   ENDDO
IF(ICOMT==KCOUNT(JLEN)) THEN
    DO JCOUNT=1,KCOUNT(JLEN) ! loop over elevations
          
      IBODY = ROBODY%REPORT_START_ROW(JLEN)+ KPNLV(JLEN,JCOUNT) -1
! adding some condition on negative observation and simulation
!      IF (ROBODY%BODY%OBSVALUE(IBODY) <= 0._JPRB) THEN 
       IF (SATBODY%RADAR_BODY%FLGDYN(IBODY) == 0) THEN
             ZREHU(JLEN,JCOUNT) = RMDI
             ROBODY%BODY%OBSVALUE(IBODY+1) = RMDI
             SATBODY%DATA(IBODY,IDX_Q_1) = RMDI ! 
      ENDIF
   ENDDO
  
ENDIF


ZDIFF=0._JPRB

   DO JCOUNT=1,KCOUNT(JLEN) ! loop over elevations

     IBODY = ROBODY%REPORT_START_ROW(JLEN)+ KPNLV(JLEN,JCOUNT) -1

      IF (ZREHU(JLEN,JCOUNT) == RMDI) CYCLE
      IF ( (ROBODY%BODY%VERTCO_REFERENCE_2(IBODY) < 3600._JPRB) .AND. &
  &         (  ROBODY%BODY%OBSVALUE(IBODY) < 15._JPRB).AND.  &
  &         (SATBODY%RADAR_BODY%FLGDYN(IBODY) > 0) ) THEN
!  &         ( ROBODY%BODY%OBSVALUE(IBODY) > 0._JPRB) )THEN
              ZREHU(JLEN,JCOUNT) = RMDI
              ROBODY%BODY%OBSVALUE(IBODY+1) = RMDI
              SATBODY%DATA(IBODY,IDX_Q_1) = RMDI
          CYCLE
      ELSEIF ( (ROBODY%BODY%VERTCO_REFERENCE_2(IBODY) > 3600._JPRB) .AND. &
  &           ( SATHDR%RADAR_STATION%IDENT(JLEN) == 7108 &
  &        .OR. SATHDR%RADAR_STATION%IDENT(JLEN) == 7510 &
  &        .OR. SATHDR%RADAR_STATION%IDENT(JLEN) == 7436 &
  &        .OR. SATHDR%RADAR_STATION%IDENT(JLEN) == 7569 &
  &        .OR. SATHDR%RADAR_STATION%IDENT(JLEN) == 7645 &
  &        .OR. SATHDR%RADAR_STATION%IDENT(JLEN) == 7745 &
  &        .OR. SATHDR%RADAR_STATION%IDENT(JLEN) == 7671 &
  &        .OR. SATHDR%RADAR_STATION%IDENT(JLEN) == 7774 ) &
  &        .AND. (ROBODY%BODY%OBSVALUE(IBODY) < 8._JPRB) &
  &        .AND. (SATBODY%RADAR_BODY%FLGDYN(IBODY) > 0) ) THEN
               ZREHU(JLEN,JCOUNT) = RMDI
               ROBODY%BODY%OBSVALUE(IBODY+1) = RMDI
               SATBODY%DATA(IBODY,IDX_Q_1) = RMDI
           CYCLE
       ELSEIF ( (ROBODY%BODY%VERTCO_REFERENCE_2(IBODY) > 3600._JPRB) &
  &        .AND. (ROBODY%BODY%OBSVALUE(IBODY) < 0._JPRB) &
  &        .AND. (SATBODY%RADAR_BODY%FLGDYN(IBODY) > 0) ) THEN
                ZREHU(JLEN,JCOUNT) = RMDI
               ROBODY%BODY%OBSVALUE(IBODY+1) = RMDI
               SATBODY%DATA(IBODY,IDX_Q_1) = RMDI
       CYCLE
      ENDIF
      IF (ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)<(PGEOPF5(JLEN,KFLEVG,1)/RG).OR.&
                   & ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)>(PGEOPF5(JLEN,1,1)/RG)) THEN
               ZREHU(JLEN,JCOUNT) = RMDI
               ROBODY%BODY%OBSVALUE(IBODY+1) = RMDI
               SATBODY%DATA(IBODY,IDX_Q_1) = RMDI !
               CYCLE
      ENDIF
      ZDENOM = 0._JPRB

        DO JPROF=1,KHORIZ ! loop over model profiles

!         IF (JLEN==1) THEN
!              DO JI=1,KFLEVG,5
!                WRITE(NULOUT,*)"PGEOPF5(1,",JI,JPROF,")",PGEOPF5(JLEN,JI,JPROF)
!                WRITE(NULOUT,*)"ROBODY%BODY%VERTCO_REFERENCE_2()"ROBODY%VERTCO_REFERENCE_2_AT_BODY))",&
! & ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)
!              ENDDO
!         ENDIF
                  ! interpolation on the altitude of each elevation
                  IF (ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)>=(PGEOPF5(JLEN,KFLEVG,JPROF)/RG).AND.&
                  & ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)<(PGEOPF5(JLEN,10,JPROF)/RG)) THEN
                     JK = COUNT((PGEOPF5(JLEN,:,JPROF)/RG)<ROBODY%BODY%VERTCO_REFERENCE_2(IBODY))
!                     WRITE(NULOUT,*)"la valeur de JK est",JK
                     IF (PGEOPF5(JLEN,KFLEVG-JK,JPROF)/=PGEOPF5(JLEN,KFLEVG-JK+1,JPROF)) THEN
                       ZZCOEF = (ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)-&
                        & PGEOPF5(JLEN,KFLEVG-JK+1,JPROF)/RG)/&
                       & (PGEOPF5(JLEN,KFLEVG-JK,JPROF)/RG-PGEOPF5(JLEN,KFLEVG-JK+1,JPROF)/RG)
                     ELSE 
                       ZZCOEF = 1.0_JPRB
                     ENDIF
                     IF (JK<KFLEVG) THEN
                       IF (PQF5(JLEN,KFLEVG-JK+1,JPROF) /= RMDI .AND. &
&                          PQF5(JLEN,KFLEVG-JK,JPROF) /= RMDI) THEN
                       ZHU(JLEN,JCOUNT,JPROF) = (1.0_JPRB - ZZCOEF)*PQF5(JLEN,KFLEVG-JK+1,JPROF)&
                      & + ZZCOEF*PQF5(JLEN,KFLEVG-JK,JPROF)
                       ELSE 
                       ZHU(JLEN,JCOUNT,JPROF) = RMDI
                       CYCLE
                       ENDIF
                     ELSE
                     ZHU(JLEN,JCOUNT,JPROF) = RMDI
                     CYCLE
                     ENDIF
                  ELSE
!                  ZHU(JLEN,JCOUNT,JPROF) = PQF5(JLEN,KFLEVG,JPROF)
                   ZHU(JLEN,JCOUNT,JPROF) = RMDI
                   CYCLE
                  ENDIF
                  ZEXP = 0._JPRB
                  ICOMT = 0
                  DO JJCOUNT=1,KCOUNT(JLEN) ! loop for zexp
                     IIBODY = ROBODY%REPORT_START_ROW(JLEN)+ KPNLV(JLEN,JJCOUNT)-1
                     IF (ROBODY%BODY%OBSVALUE(IIBODY)/=RMDI .AND. &
                     & PREFL2D(JLEN,JJCOUNT,JPROF)/=RMDI) THEN
                     ICOMT = ICOMT + 1
                     IF (SATBODY%RADAR_BODY%FLGDYN(IIBODY) == 0 &
&                   .AND. PREFL2D(JLEN,JJCOUNT,JPROF) < ROBODY%BODY%OBSVALUE(IIBODY)) THEN
   PREFL2D(JLEN,JJCOUNT,JPROF) = ROBODY%BODY%OBSVALUE(IIBODY) ! comparison to threshold...
! ... because we don't have information below
                     ENDIF
                     ZEXP = ZEXP + (ROBODY%BODY%OBSVALUE(IIBODY)-&
                            & PREFL2D(JLEN,JJCOUNT,JPROF))**2
                     ENDIF
                  ENDDO ! loop for zexp

                    IF (ICOMT/=0) THEN
                            ZEXP = ZEXP/ZXSIG**2/ICOMT
                            ZEXP = EXP(-0.5_JPRB*ZEXP)
                            IF ((ZHU(JLEN,JCOUNT,JPROF)/=RMDI) .AND.(ZREHU(JLEN,JCOUNT)/=RMDI)) THEN
                               ZREHU(JLEN,JCOUNT)= ZREHU(JLEN,JCOUNT) + &
                               & ZHU(JLEN,JCOUNT,JPROF)*ZEXP
                               ZREFRETR(JLEN,JCOUNT)=ZREFRETR(JLEN,JCOUNT) + &
                             & PREFL2D(JLEN,JCOUNT,JPROF)*ZEXP
!                               SATBODY%RADAR_BODY%Q_1DV(IBODY)= &
!                                    SATBODY%RADAR_BODY%Q_1DV(IBODY) + &
!                                    PREFL2D(JLEN,JCOUNT,JPROF)*ZEXP
                               ZDENOM = ZDENOM + ZEXP
                            ENDIF
                    ENDIF

        ENDDO ! loop over model profiles
! une fois sorti des profiles voisins on norme 
     IF (ZDENOM>TINY(1._JPRB) .AND. ZREHU(JLEN,JCOUNT)/= RMDI .AND. &
&              PREFL2D(JLEN,JCOUNT,1)/=RMDI) THEN
               ZREHU(JLEN,JCOUNT) = ZREHU(JLEN,JCOUNT)/ZDENOM
               SATBODY%DATA(IBODY,IDX_Q_1) = ZREHU(JLEN,JCOUNT)
               ROBODY%BODY%OBSVALUE(IBODY+1) = ZREHU(JLEN,JCOUNT)
!               SATBODY%DATA(IBODY,IDX_Q_1)=SATBODY%DATA(IBODY,IDX_Q_1)/ZDENOM
               SATBODY%RADAR_BODY%Q_1DV(IBODY)= ZREFRETR(JLEN,JCOUNT)/ZDENOM
!               SATBODY%RADAR_BODY%Q_1DV(IBODY)= &
!                  &     SATBODY%RADAR_BODY%Q_1DV(IBODY)/ZDENOM
               ZDIFF=ZDIFF+(ROBODY%BODY%OBSVALUE(IBODY)-SATBODY%RADAR_BODY%Q_1DV(IBODY))* &
          &                (ROBODY%BODY%OBSVALUE(IBODY)-SATBODY%RADAR_BODY%Q_1DV(IBODY))
     ELSE                     
               ZREHU(JLEN,JCOUNT)= RMDI ! pas de solution
               ROBODY%BODY%OBSVALUE(IBODY+1) = RMDI ! pas de solution car ma norme est nulle
               SATBODY%DATA(IBODY,IDX_Q_1) = RMDI
               SATBODY%RADAR_BODY%Q_1DV(IBODY) = RMDI
!               ZDIFF=RMDI
     ENDIF

! below interpolation of the pression level on altitude of the observation
         IF (ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)>=(PGEOPF5(JLEN,KFLEVG,1)/RG).AND.&
                   & ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)<=(PGEOPF5(JLEN,1,1)/RG)) THEN

                     JK = COUNT((PGEOPF5(JLEN,:,1)/RG)<=ROBODY%BODY%VERTCO_REFERENCE_2(IBODY))

                     ZZCOEFINTP = (ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)-PGEOPF5(JLEN,KFLEVG-JK+1,1)/RG)/ &
              &      (PGEOPF5(JLEN,KFLEVG-JK,1)/RG-PGEOPF5(JLEN,KFLEVG-JK+1,1)/RG) 
                     PPRESPIX(JLEN,JCOUNT)=LOG(PPRESF5(JLEN,KFLEVG-JK+1,1))+&
              &      (LOG(PPRESF5(JLEN,KFLEVG-JK,1))-LOG(PPRESF5(JLEN,KFLEVG-JK+1,1)))* &
              &      ZZCOEFINTP 

                     ROBODY%BODY%VERTCO_REFERENCE_1(IBODY+1)=EXP(PPRESPIX(JLEN,JCOUNT))

!   WRITE(NULOUT,*)"ROBODY%BODY%VARNO()"ROBODY%VARNO_AT_BODY)) de IBODY+1,pres(pix),jk,pres(jk)",&
! &ROBODY%BODY%VARNO(IBODY+1)&
!    & ,ROBODY%BODY%VERTCO_REFERENCE_1(IBODY+1),JK,PPRESF5(JLEN,KFLEVG-JK+1,1),ZZCOEFINTP,& 
!&                    (LOG(PPRESF5(JLEN,KFLEVG-JK,1))-LOG(PPRESF5(JLEN,KFLEVG-JK+1,1)))
         ELSE 
           CYCLE
         ENDIF
   ENDDO ! loop over elevations

DO JCOUNT=1,KCOUNT(JLEN) ! loop over elevations

   IBODY = ROBODY%REPORT_START_ROW(JLEN)+ KPNLV(JLEN,JCOUNT) -1
   IF(COUNT(ZREHU(JLEN,1:KCOUNT(JLEN))/= RMDI)/=0) THEN
!      SATBODY%RADAR_BODY%Q_1DV(IBODY)=ZDIFF/COUNT(ZREHU(JLEN,1:KCOUNT(JLEN))/= RMDI)
        IF (((ZDIFF/COUNT(ZREHU(JLEN,1:KCOUNT(JLEN))/= RMDI))>400.0_JPRB) &
        & .OR. ZREHU(JLEN,JCOUNT)<=0._JPRB &
        & .OR. ZREHU(JLEN,JCOUNT)>120._JPRB) THEN
         ZREHU(JLEN,JCOUNT)= RMDI ! pas de solution
         ROBODY%BODY%OBSVALUE(IBODY+1) = RMDI !
         SATBODY%DATA(IBODY,IDX_Q_1) = RMDI
!WRITE(NULOUT,*) "INV 1D, LATLON"%DATA(JLEN%LAT_AT_HDR)%DATA(JLEN%LON_AT_HDR), &
!SATBODY%RADAR_BODY%Q_1DV(IBODY),ROBODY%BODY%OBSVALUE(IBODY)
        ENDIF
!   ELSE
!      SATBODY%RADAR_BODY%Q_1DV(IBODY)=RMDI
   ENDIF
ENDDO


WRITE(NULOUT,*)" L IDENTIFICATION DU RADAR EST LA SUIVANTE",SATHDR%RADAR_STATION%IDENT(JLEN)
ENDDO ! loop over obs columns
IF (LHOOK) CALL DR_HOOK('INV_REFL1DSTAT',1,ZHOOK_HANDLE)


END SUBROUTINE INV_REFL1DSTAT

