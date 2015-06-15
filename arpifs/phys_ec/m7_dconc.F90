 SUBROUTINE M7_DCONC (KIDIA, KFDIA, KLON, KLEV, PAERML, PAERNL, PM6DRY)
  !
  !    *m7_dconc*  changes aerosol numbers and masses to account for
  !                condensational growth of the mode mean radii
  !  
  !    Authors:
  !    --------
  !    J. Wilson and E. Vignati, JRC (original source)            May 2000
  !    P. Stier, MPI-MET (f90 version, changes, comments)             2001
  !
  !    Purpose:
  !    --------
  !    This routine repartitions aerosol number and mass between the
  !    the modes to account for condensational growth and the formation
  !    of an accumulation mode from the upper tail of the aitken mode.
  !
  !    Interface:
  !    ----------
  !    *m7_dconc* is called from *m7*
  !
  !    Method:
  !    -------
  !    The routine calculates the cumulativ number and mass distribution of the
  !    modes up to the respective mode boundary:
  !
  !                        / x                              _
  !                 N      |       1           1   ln(R)-ln(R)  2
  !    N(0,x) = ---------  |   --------  exp(- - ( ----------- )   ) d ln(R) 
  !             ln(sigma)  |   sqrt(2PI)       2    ln(sigma)
  !                        / 0 
  !                         
  !                         /tx                   2
  !                        |        1            t
  !           =     N      |     --------  exp(- - ) d t 
  !                        |     sqrt(2PI)       2 
  !                        /-inf
  ! 
  !    where:                   
  !
  !                        _
  !               ln(R)-ln(R)
  !    t      =   -----------
  !                ln(sigma)
  !
  !    and:
  !                        _
  !               ln(x)-ln(R)
  !    tx     =   -----------
  !                ln(sigma)
  !    _
  !    R is the Count Mean Radius or the Mass Mean Radius.
  !
  !    Practically, the routine m7_cumnor calculates the fraction of the number and
  !    mass distribution for each mode lying below the respective upper mode boundary (1).
  !    In a next step the net fraction of each mode lying between the upper and lower
  !    mode boundaries are summed up (2) and the numbers and masses exceeding the mode
  !    boundaries are transfered to the neighboring larger mode (3). 
  !    Finally, these quantities are stored in the respective arrays
  !    paernl and paerml (4).
  !    The repartititioning is currently only done for the soluble modes as it is
  !    assumed that insoluble modes are rather transfered to the soluble modes 
  !    and grow as soluble particles.
  !
  !    Externals:
  !    ----------
  !    None
  !
  !--- Parameter list:
  !
  !    paerml(klon ,klev,naermod)= total aerosol mass for each compound 
  !                                [molec. cm-3 for sulfate and ug m-3 for others]
  !    paernl(klon ,klev,nmod)   = aerosol number for each mode [cm-3]  !
  !    sigma(jmod)               = standard deviation of mode jmod [1]
  !    crdiv                     = threshold radii between the different modes [cm]
  !                                crdiv(jmod) is the lower bound and crdiv(jmod+1) is 
  !                                the upper bound of the respective mode
  !
  !--- Local Variables:
  !
  !    zfconn(:,:,jnum,jmod)     = absolute fraction of the number of particles in mode jmod, 
  !                                with CMD=2*pm6dry(jmod) and a geometric standard 
  !                                deviation zrcsig, that are smaller than crdiv(jnum+1).
  !                                I.e. with 0 < CMD < crdiv(jnum+1) [1]
  !    zfconm(:,:,jnum,jmod)     = absolute fraction of the mass in mode jmod, 
  !                                with CMD=2*pm6dry(jmod) and a geometric standard 
  !                                deviation zrcsig, that are smaller than crdiv(jnum+1).
  !                                I.e. with 0 < CMD < crdiv(jnum+1) [1]
  ! 
  !  Modifications:
  !  --------------
  !  20091112: JJMorcrette, Adaptation to ECMWF IFS 
  !

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YO_AERO_M7 ,ONLY : SIGMA, CRDIV,          &
  &                    NMOD,  NAERMOD, NSOL,  &
  &                    ISO4NS,ISO4KS,  ISO4AS,&
  &                    IBCKS, IBCAS,   IBCCS, &
  &                    IOCKS, IOCAS,   IOCCS, &
  &                    ISSAS, ISSCS,          &
  &                    IDUAS, IDUCS,          &
  &                    AVO,     WH2SO4,       &
  &                    DH2SO4,DBC,     DOC,   &
  &                    DNACL, DDUST,          &
  &                    CMR2RAM,CMEDR2MMEDR

USE YOMCST    ,ONLY : RPI
USE YOMLUN    ,ONLY : NULOUT

  IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN) :: & 
  & PM6DRY(KLON ,KLEV,NSOL)
REAL(KIND=JPRB),INTENT(INOUT) :: & 
  & PAERML(KLON ,KLEV,NAERMOD), PAERNL(KLON ,KLEV,NMOD)

  ! Local variables:
  !
INTEGER(KIND=JPIM) :: JMOD,          JNUM,          JL,           JK

REAL(KIND=JPRB):: ZRCSIG,        ZARG1,         ZARG2,        ZDPMM,         ZDPCM,   &
  &               ZARG3,         ZDPAM,         ZCONGN,       ZCONGM,        ZDUMMY,  &
  &               ZR1,           ZR2,           ZTTNJ,        ZAVNJ,         ZMRJ,    &
  &               ZMT,           ZNT,           ZAVMT,        ZMCR,                   &
  &               ZNTNEW,        ZDM,           ZEPS

REAL(KIND=JPRB):: ZAMBC2(4),     ZAMBC3(4),     ZAMBC4(4),                            &
  &               ZAMOC2(4),     ZAMOC3(4),     ZAMOC4(4),                            &
  &               ZAMSS3(4),     ZAMSS4(4),                                           &
  &               ZAMDU3(4),     ZAMDU4(4)

REAL(KIND=JPRB):: ZTOTMASS(KLON ,KLEV)

REAL(KIND=JPRB):: ZSUMN(KLON ,KLEV,NMOD),       ZSUMM(KLON ,KLEV,NMOD),               &
  &               ZSUMBC(KLON ,KLEV,3),         ZSUMOC(KLON ,KLEV,3),                 &
  &               ZSUMSS(KLON ,KLEV,2),         ZSUMDU(KLON ,KLEV,2)
 
REAL(KIND=JPRB):: ZFCONN(KLON ,KLEV,NSOL,NSOL), ZFCONM(KLON ,KLEV,NSOL,NSOL)

#include "m7_cumnor.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_DCONC',0,ZHOOK_HANDLE)

  !--- 0) Initialisations: ----------------------------------------------------------

!!  zeps=EPSILON(1.0_JPRB)
!  zeps=100._JPRB*TINY(1.0_JPRB)
  ZEPS=1.E-32_JPRB

  WRITE(NULOUT,FMT='(''m7_dconc ZEPS, NSOL ='',E10.3,I5)') zeps, nsol 

  ZSUMN(:,:,:)    = 0._JPRB
  ZSUMM(:,:,:)    = 0._JPRB
  ZSUMBC(:,:,:)   = 0._JPRB
  ZSUMOC(:,:,:)   = 0._JPRB
  ZSUMSS(:,:,:)   = 0._JPRB
  ZSUMDU(:,:,:)   = 0._JPRB

  ZFCONM(:,:,:,:) = 0._JPRB
  ZFCONN(:,:,:,:) = 0._JPRB

  !
  !--- 1) Identify how much the mode jmod has grown into the next higher mode -------
  !
  DO JMOD=1,NSOL-1

     !--- Total mass of the mode in equivalent molecules of sulfate:

     SELECT CASE(JMOD)
     CASE(1)
        ZTOTMASS(KIDIA:KFDIA,:) = PAERML(KIDIA:KFDIA,:,ISO4NS)
     CASE(2)
        ZTOTMASS(KIDIA:KFDIA,:) = PAERML(KIDIA:KFDIA,:,ISO4KS) + &
          &                      (PAERML(KIDIA:KFDIA,:,IBCKS)/DBC+PAERML(KIDIA:KFDIA,:,IOCKS)/DOC)  &
          &                      *DH2SO4/WH2SO4*AVO*1.E-12_JPRB
     CASE(3)
        ZTOTMASS(KIDIA:KFDIA,:) = PAERML(KIDIA:KFDIA,:,ISO4AS) + &
          &                      (PAERML(KIDIA:KFDIA,:,IBCAS)/DBC+PAERML(KIDIA:KFDIA,:,IOCAS)/DOC+  &
          &                       PAERML(KIDIA:KFDIA,:,ISSAS)/DNACL+PAERML(KIDIA:KFDIA,:,IDUAS)/DDUST) &
          &                      *DH2SO4/WH2SO4*AVO*1.E-12_JPRB
     END SELECT

     DO JNUM=JMOD,NSOL-1
        DO JK=1,KLEV
           DO JL=KIDIA,KFDIA
              IF (PAERNL(JL,JK,JMOD)  >  ZEPS .AND. PM6DRY(JL,JK,JMOD)  >  0.0_JPRB) THEN

                WRITE(NULOUT,FMT='(''m7_dconc_1 '',4I5,2E12.5)') jnum,jmod,jk,jl, paernl(jl,jk,jmod),pm6dry(jl,jk,jmod) 

                 !--- 1.1) Calculate necessary parameters:                 

                 !--- Geometric Standard Deviation:
                 ZRCSIG=LOG(SIGMA(JMOD))

                 !--- Mass Median Radius:
                 ZARG1=PM6DRY(JL,JK,JMOD)*CMEDR2MMEDR(JMOD)

                 !--- Count Median Radius:
                 ZARG2=PM6DRY(JL,JK,JMOD)

                 !--- Threshold radius between the modes:
                 ZARG3=CRDIV(JNUM+1)

                 !--- Transfer to logarithmic scale:
                 ZDPMM=LOG(ZARG1)
                 ZDPCM=LOG(ZARG2)
                 ZDPAM=LOG(ZARG3)

                 !--- Distance of the CMD of the mode from the threshold mode  
                 !    diameter in terms of geometric standard deviations:

                 ZCONGN=(ZDPAM-ZDPCM)/ZRCSIG

                 !--- Distance of the MMD of the mode from the threshold mode  
                 !    diameter in terms of geometric standard deviations (t):

                 ZCONGM=(ZDPAM-ZDPMM)/ZRCSIG

                 !--- Calculate the cumulative of the log-normal number distribution:

                 CALL M7_CUMNOR(ZCONGN,ZFCONN(JL,JK,JNUM,JMOD),ZDUMMY)

                 !--- Limit transfer only to adjacent modes:

                 IF (JNUM  >  JMOD) THEN
                    ZFCONN(JL,JK,JNUM,JMOD)= 1.0_JPRB
                 ENDIF

                 !--- Set minimum radius and maximum radius:

                 ZR1 = CRDIV(JMOD)
                 ZR2 = CRDIV(JMOD+1)

                 !--- Radius of average mass for a lognormal distribution

                 ZDM = EXP((LOG(ZR1)+LOG(ZR2))/2.0_JPRB)*CMR2RAM(JMOD)

                 !--- Average mass contained in the mode

                 ZTTNJ = ZTOTMASS(JL,JK)/PAERNL(JL,JK,JMOD)

                 !--- Average number of sulfate molecules or equivalent for mixed modes,
                 !    for a particle with radius zdm

                 ZAVNJ=ZDM**3.0_JPRB*RPI*AVO*DH2SO4/WH2SO4/0.75_JPRB

                 !--- If the average mass contained in the mode is larger than the average mass
                 !    for a particle with radius zdm, the transfer of number and mass is done,
                 !    else there is no transfer

                 IF (ZTTNJ  >  ZAVNJ .AND. JNUM  ==  JMOD) THEN

                    !--- Mass remaining in the mode

                    ZMRJ=ZFCONN(JL,JK,JNUM,JMOD)*PAERNL(JL,JK,JMOD)*ZAVNJ

                    !--- Mass transferred

                    ZMT=ZTOTMASS(JL,JK)-ZMRJ

                    !--- Numbers transferred 

                    ZNT=(1.0_JPRB-ZFCONN(JL,JK,JNUM,JMOD))*PAERNL(JL,JK,JMOD)

                    !--- Average mass of particles transferred

                    IF(ZNT>ZEPS) THEN
                       ZAVMT=ZMT/ZNT
                    ELSE
                       ZAVMT=0._JPRB
                    ENDIF

                    !--- Average mass of particles of radius zr2

                    ZMCR=(ZR2*CMR2RAM(JMOD))**3*RPI*AVO*DH2SO4/WH2SO4/0.75_JPRB

                    !--- If the average mass of particle transferred is smaller than the average mass
                    !    mass of particles with radius zr2 then reduce the particles transferred
                    !    so that zavmt=zmcr, else calculate the mass fraction transferred zfconmj

                    IF (ZAVMT  <  ZMCR) THEN
                       ZNTNEW = ZMT/ZMCR
                       ZFCONN(JL,JK,JNUM,JMOD) = 1.0_JPRB - ZNTNEW/PAERNL(JL,JK,JMOD)
                    ENDIF
                    ZFCONM(JL,JK,JNUM,JMOD)=ZMRJ/ZTOTMASS(JL,JK)
                 ELSE
                    ZFCONN(JL,JK,JNUM,JMOD)=1._JPRB
                    ZFCONM(JL,JK,JNUM,JMOD)=1._JPRB
                 ENDIF
              ELSE
                 ZFCONN(JL,JK,JNUM,JMOD)=1._JPRB
                 ZFCONM(JL,JK,JNUM,JMOD)=1._JPRB
              ENDIF
           ENDDO
        ENDDO
     ENDDO
  ENDDO

  DO JMOD=1,NSOL
     DO JK=1,KLEV
        DO JL=KIDIA,KFDIA           

           !--- 2) Calculate the net fraction of mode jmod that is transfered -------
           !       to the mode jnew zfconn(:,:,jnew,jmod) :
           
           !--- Numbers:
           ZFCONN(JL,JK,4,JMOD)=1.0_JPRB            -ZFCONN(JL,JK,3,JMOD)
           ZFCONN(JL,JK,3,JMOD)=ZFCONN(JL,JK,3,JMOD)-ZFCONN(JL,JK,2,JMOD)
           ZFCONN(JL,JK,2,JMOD)=ZFCONN(JL,JK,2,JMOD)-ZFCONN(JL,JK,1,JMOD)

           !--- Mass:
           ZFCONM(JL,JK,4,JMOD)=1.0_JPRB            -ZFCONM(JL,JK,3,JMOD)
           ZFCONM(JL,JK,3,JMOD)=ZFCONM(JL,JK,3,JMOD)-ZFCONM(JL,JK,2,JMOD)
           ZFCONM(JL,JK,2,JMOD)=ZFCONM(JL,JK,2,JMOD)-ZFCONM(JL,JK,1,JMOD)

           !--- 3) Sum the net masses and numbers transfered between the modes: -----

           !--- 3.1) Soluble mode numbers and sulfate mass:

           ZSUMN(JL,JK,1)=ZSUMN(JL,JK,1)+PAERNL(JL,JK,JMOD)*ZFCONN(JL,JK,1,JMOD)
           ZSUMM(JL,JK,1)=ZSUMM(JL,JK,1)+PAERML(JL,JK,JMOD)*ZFCONM(JL,JK,1,JMOD)
           ZSUMN(JL,JK,2)=ZSUMN(JL,JK,2)+PAERNL(JL,JK,JMOD)*ZFCONN(JL,JK,2,JMOD)
           ZSUMM(JL,JK,2)=ZSUMM(JL,JK,2)+PAERML(JL,JK,JMOD)*ZFCONM(JL,JK,2,JMOD)
           ZSUMN(JL,JK,3)=ZSUMN(JL,JK,3)+PAERNL(JL,JK,JMOD)*ZFCONN(JL,JK,3,JMOD)
           ZSUMM(JL,JK,3)=ZSUMM(JL,JK,3)+PAERML(JL,JK,JMOD)*ZFCONM(JL,JK,3,JMOD)
           ZSUMN(JL,JK,4)=ZSUMN(JL,JK,4)+PAERNL(JL,JK,JMOD)*ZFCONN(JL,JK,4,JMOD)
           ZSUMM(JL,JK,4)=ZSUMM(JL,JK,4)+PAERML(JL,JK,JMOD)*ZFCONM(JL,JK,4,JMOD)

        ENDDO
     ENDDO
  ENDDO

  DO JK=1,KLEV
     DO JL=KIDIA,KFDIA

        !--- 3.2) Non-sulfate masses:

        ZAMBC2(2)=PAERML(JL,JK,IBCKS)*ZFCONM(JL,JK,2,2)
        ZAMBC2(3)=PAERML(JL,JK,IBCKS)*ZFCONM(JL,JK,3,2)
        ZAMBC2(4)=PAERML(JL,JK,IBCKS)*ZFCONM(JL,JK,4,2)
        ZAMOC2(2)=PAERML(JL,JK,IOCKS)*ZFCONM(JL,JK,2,2)
        ZAMOC2(3)=PAERML(JL,JK,IOCKS)*ZFCONM(JL,JK,3,2)
        ZAMOC2(4)=PAERML(JL,JK,IOCKS)*ZFCONM(JL,JK,4,2)
        ZAMBC3(3)=PAERML(JL,JK,IBCAS)*ZFCONM(JL,JK,3,3)
        ZAMBC3(4)=PAERML(JL,JK,IBCAS)*ZFCONM(JL,JK,4,3)
        ZAMOC3(3)=PAERML(JL,JK,IOCAS)*ZFCONM(JL,JK,3,3)
        ZAMOC3(4)=PAERML(JL,JK,IOCAS)*ZFCONM(JL,JK,4,3)
        ZAMBC4(4)=PAERML(JL,JK,IBCCS)
        ZAMOC4(4)=PAERML(JL,JK,IOCCS)
        ZAMSS3(3)=PAERML(JL,JK,ISSAS)*ZFCONM(JL,JK,3,3)
        ZAMSS3(4)=PAERML(JL,JK,ISSAS)*ZFCONM(JL,JK,4,3)
        ZAMDU3(3)=PAERML(JL,JK,IDUAS)*ZFCONM(JL,JK,3,3)
        ZAMDU3(4)=PAERML(JL,JK,IDUAS)*ZFCONM(JL,JK,4,3)
        ZAMSS4(4)=PAERML(JL,JK,ISSCS)
        ZAMDU4(4)=PAERML(JL,JK,IDUCS)
        
        ZSUMBC(JL,JK,1)=ZAMBC2(2)
        ZSUMBC(JL,JK,2)=ZAMBC2(3)+ZAMBC3(3)
        ZSUMBC(JL,JK,3)=ZAMBC2(4)+ZAMBC3(4)+ZAMBC4(4)
        ZSUMOC(JL,JK,1)=ZAMOC2(2)
        ZSUMOC(JL,JK,2)=ZAMOC2(3)+ZAMOC3(3)
        ZSUMOC(JL,JK,3)=ZAMOC2(4)+ZAMOC3(4)+ZAMOC4(4)
        ZSUMSS(JL,JK,1)=ZAMSS3(3)
        ZSUMSS(JL,JK,2)=ZAMSS3(4)+ZAMSS4(4)
        ZSUMDU(JL,JK,1)=ZAMDU3(3)
        ZSUMDU(JL,JK,2)=ZAMDU3(4)+ZAMDU4(4)

     ENDDO
  ENDDO

  !--- 4) Store final masses and numbers of the modes: ------------------------

  DO JMOD=1,NSOL
     DO JK=1,KLEV
        DO JL=KIDIA,KFDIA

           !--- Particle numbers:

           PAERNL(JL,JK,JMOD)=ZSUMN(JL,JK,JMOD)

           !--- Sulfate mass:

           PAERML(JL,JK,JMOD)=ZSUMM(JL,JK,JMOD)

        ENDDO
     ENDDO
  ENDDO

  !--- Non sulfate masses:

  DO JK=1,KLEV
     DO JL=KIDIA,KFDIA

        PAERML(JL,JK,IBCKS)=ZSUMBC(JL,JK,1)
        PAERML(JL,JK,IBCAS)=ZSUMBC(JL,JK,2)
        PAERML(JL,JK,IBCCS)=ZSUMBC(JL,JK,3)
        PAERML(JL,JK,IOCKS)=ZSUMOC(JL,JK,1)
        PAERML(JL,JK,IOCAS)=ZSUMOC(JL,JK,2)
        PAERML(JL,JK,IOCCS)=ZSUMOC(JL,JK,3)
        PAERML(JL,JK,ISSAS)=ZSUMSS(JL,JK,1)
        PAERML(JL,JK,ISSCS)=ZSUMSS(JL,JK,2)
        PAERML(JL,JK,IDUAS)=ZSUMDU(JL,JK,1)
        PAERML(JL,JK,IDUCS)=ZSUMDU(JL,JK,2)

     ENDDO
  ENDDO

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_DCONC',1,ZHOOK_HANDLE)
END SUBROUTINE M7_DCONC
