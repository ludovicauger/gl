SUBROUTINE RADCBDY(KST,KEND,KLEV,KSPROMA,&
 & PSMU0   ,PSHTI,&
 & PSLWFC  ,PSSWFC   ,PSFRTH   ,PSFRSO, PSFRSOD,&
 & PSEMIT  ,PSSUDU   ,PSUVDF   ,PSPARF, PSPARCF, PSTINCF, &
 & PBMU0   ,PBHTI,&
 & PBLWFC  ,PBSWFC   ,PBFRTH   ,PBFRSO, PBFRSOD,&
 & PBEMIT  ,PBSUDU   ,PBUVDF   ,PBPARF, PBPARCF, PBTINCF &
 & )  

!**** *RADCBDY* - EXCHANGE RADIATION COURSE GRID BOUNDARY DATA

!     Purpose.
!     --------
!              EXCHANGE COURSE GRID BOUNDARY DATA FOR RADIATION 
!              INTERPOLATION SCHEME

!**   Interface.
!     ----------
!        *CALL* *RADCBDY( ...

!        Explicit arguments : 
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        George Mozdzynski 95-3-10

!     Modifications.
!     --------------
!        JJMorcrette 990128   : sunshine duration
!        D.Dent      00-09-01 : convert from MPE to MPL
!        JJMorcrette 02-09-01 : UV & PAR
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        JJMorcrette 20060721 PP of clear-sky PAR and TOA incident solar radiation
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARRINT  , ONLY : JPRADCT
USE YOMCT0   , ONLY : NPROC    ,N_REGIONS   ,N_REGIONS_NS
USE YOMDIM   , ONLY : NDGENL   ,NDLON
USE YOMLUN   , ONLY : NULERR
USE YOMTAG   , ONLY : MTAGRCBDY
USE YOMMP    , ONLY : NPRCIDS  ,MY_REGION_NS   ,MY_REGION_EW   ,NONL     ,NPTRFLOFF
USE YOMPRAD  , ONLY :   NRIMAX   ,NRCSNDW  ,NRCSNDE  ,&
 & NRCRCVW  ,NRCRCVE  ,NRCSNDT  ,NRCRCVT  ,NRCRCVWO ,&
 & NRCRCVEO  
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSMU0(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSHTI(KSPROMA,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLWFC(KSPROMA,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSSWFC(KSPROMA,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSFRTH(KSPROMA,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSFRSO(KSPROMA,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSFRSOD(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSEMIT(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSSUDU(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSUVDF(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPARF(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPARCF(KSPROMA), PSTINCF(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBMU0(JPRADCT,NDGENL) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBHTI(JPRADCT,KLEV+1,NDGENL) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBLWFC(JPRADCT,KLEV+1,NDGENL) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBSWFC(JPRADCT,KLEV+1,NDGENL) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBFRTH(JPRADCT,KLEV+1,NDGENL) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBFRSO(JPRADCT,KLEV+1,NDGENL) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBFRSOD(JPRADCT,NDGENL) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBEMIT(JPRADCT,NDGENL) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBSUDU(JPRADCT,NDGENL) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBUVDF(JPRADCT,NDGENL) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBPARF(JPRADCT,NDGENL) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBPARCF(JPRADCT,NDGENL), PBTINCF(JPRADCT,NDGENL) 
REAL(KIND=JPRB) :: ZBUF((5*(KLEV+1)+8)*JPRADCT*NDGENL)

INTEGER(KIND=JPIM) :: IBEG, IBUFLEN, ICOFF, ICRCV, ICSND, IEND,&
 & IMAX, IOFF, IPOS, IRCV, ILRECV, &
 & IRECV, ISEND, ISND, ITAG, JA, JB, &
 & JGL, JJPASS, JK, JL, JL1, JWE  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RADCBDY',0,ZHOOK_HANDLE)
IBUFLEN=(5*(KLEV+1)+6)*JPRADCT*NDGENL

! FOR JJPASS=1 SEND TO AND RECEIVE FROM OTHER PROCESSORS
! FOR JJPASS=2 PERFORM BOUNDARY UPDATES THAT REQUIRE DATA FROM THIS PROCESSOR

DO JJPASS=1,2

! SEND BOUNDARY DATA TO OTHERS

  DO JA=MY_REGION_NS-1,MY_REGION_NS+1
    IF( JA < 1.OR.JA > N_REGIONS_NS ) CYCLE
    IF( JJPASS == 2.AND.JA /= MY_REGION_NS ) CYCLE
    DO JB=1,N_REGIONS(JA)
      IF( JJPASS == 2.AND.JB /= MY_REGION_EW) CYCLE
      IF( NRCSNDT(JB,JA-MY_REGION_NS) == 0 )THEN
        CYCLE
      ENDIF
      IPOS=0
      ISND=0

! AVOID SENDING TO SELF (ON JJPASS=1)

      IF( .NOT.(JJPASS == 1.AND.JA == MY_REGION_NS.AND.JB == MY_REGION_EW) )THEN
        IOFF=0
        IBEG=KST
        DO JGL=1,NDGENL

          IF( NONL(NPTRFLOFF+JGL,MY_REGION_EW) < 0.OR.&
             & NONL(NPTRFLOFF+JGL,MY_REGION_EW) > NDLON )THEN  
            WRITE(NULERR,'(" RADCBDY : NONL(NPTRFLOFF+JGL,",&
             & "MY_REGION_EW) BAD, JGL=",I4," MY_REGION_NS=",I4," MY_REGION_EW=",I4,&
             & " NONL(NPTRFLOFF+JGL,MY_REGION_EW)=",I4)')&
             & JGL, MY_REGION_NS, MY_REGION_EW, NONL(NPTRFLOFF+JGL,MY_REGION_EW)  
            CALL ABOR1(' **RADCBDY** NONL(NPTRFLOFF+JGL,MY_REGION_EW'//') BAD')
          ENDIF

          IF( NONL(NPTRFLOFF+JGL,MY_REGION_EW) == 0 ) CYCLE

          IEND=IBEG+NONL(NPTRFLOFF+JGL,MY_REGION_EW)-1
          IMAX =NRIMAX (JGL,MY_REGION_EW)

          DO JWE=1,2
            IF( JWE == 1 )THEN
              ICSND=NRCSNDE(JGL,JB,JA-MY_REGION_NS)
              ICOFF=IOFF+IMAX-ICSND
            ELSE
              ICSND=NRCSNDW(JGL,JB,JA-MY_REGION_NS)
              ICOFF=IOFF
            ENDIF
            ISND=ISND+ICSND
            DO JL=1,ICSND
              JL1=JL+ICOFF
              IPOS=IPOS+1
              ZBUF(IPOS)=PSMU0(JL1        )
              IPOS=IPOS+1
              ZBUF(IPOS)=PSFRSOD(JL1      )
              IPOS=IPOS+1
              ZBUF(IPOS)=PSEMIT (JL1      )
              IPOS=IPOS+1
              ZBUF(IPOS)=PSSUDU (JL1      )
              IPOS=IPOS+1
              ZBUF(IPOS)=PSUVDF (JL1      )
              IPOS=IPOS+1
              ZBUF(IPOS)=PSPARF (JL1      )
              IPOS=IPOS+1
              ZBUF(IPOS)=PSPARCF(JL1      )
              IPOS=IPOS+1
              ZBUF(IPOS)=PSTINCF(JL1      )
              DO JK=1,KLEV+1
                IPOS=IPOS+1
                ZBUF(IPOS)=PSHTI (JL1, JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSFRSO(JL1, JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSFRTH(JL1, JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSSWFC(JL1, JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSLWFC(JL1, JK)
              ENDDO
            ENDDO
          ENDDO

          IOFF=IOFF+IMAX
          IBEG=IBEG+NONL(NPTRFLOFF+JGL,MY_REGION_EW)
        ENDDO
        IF( KEND /= IBEG-1 )THEN
          WRITE(NULERR,'(" RADCBDY At 1200 KEND /= IBEG-1, KEND=",&
           & I6," IBEG=",I6)') KEND,IBEG  
          CALL ABOR1(' **RADCBDY** At 1200 KEND /= IBEG-1')
        ENDIF
        IF( IPOS > IBUFLEN )THEN
          WRITE(NULERR,'(" RADCBDY At 1200 IPOS > IBUFLEN,IPOS=",&
           & I6," IBUFLEN=",I6)') IPOS,IBUFLEN  
          CALL ABOR1(' **RADCBDY** At 1200 IPOS > IBUFLEN')
        ENDIF
        IF( ISND /= NRCSNDT(JB,JA-MY_REGION_NS) )THEN
          WRITE(NULERR,'(" RADCBDY At 1200 ISND /= NRCSNDT",&
           & " ISND=",I6," JB=",I3," JA=",I3,&
           & " NRCSNDT(JB,JA-MY_REGION_NS)=",&
           & I6)') ISND,JB,JA,NRCSNDT(JB,JA-MY_REGION_NS)  
          CALL ABOR1(' **RADCBDY** At 1200 ISND /= NRCSNDT')
        ENDIF

        ITAG=mtagrcbdy+1
        CALL GSTATS(613,0)
        CALL SET2PE(ISEND,JA,JB,0,0)
        IF( JJPASS == 1.AND.IPOS > 0 )THEN
          CALL MPL_SEND(ZBUF(1:IPOS),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
           & CDSTRING='RADCBDY:')  
          CALL GSTATS(613,1)
        ENDIF
      ENDIF
    ENDDO
  ENDDO

! RECEIVE BOUNDARY DATA FROM OTHERS

  DO JA=MY_REGION_NS-1,MY_REGION_NS+1
    IF( JA < 1.OR.JA > N_REGIONS_NS ) CYCLE
    IF( JJPASS == 2.AND.JA /= MY_REGION_NS ) CYCLE
    DO JB=1,N_REGIONS(JA)
      IF( JJPASS == 2.AND.JB /= MY_REGION_EW) CYCLE
      IF( NRCRCVT(JB,JA-MY_REGION_NS) == 0 )THEN
        CYCLE
      ENDIF
      IPOS=0
      IRCV=0

! AVOID RECEIVING FROM SELF (ON JJPASS=1)

      IF( .NOT.(JJPASS == 1.AND.JA == MY_REGION_NS.AND.JB == MY_REGION_EW) )THEN

        ITAG=mtagrcbdy+1
        CALL GSTATS(613,0)
        CALL SET2PE(IRECV,JA,JB,0,0)
        IF( JJPASS == 1 )THEN
          CALL MPL_RECV(ZBUF(1:IBUFLEN),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
           & KOUNT=ILRECV,CDSTRING='RADCBDY:')  
        ENDIF
        CALL GSTATS(613,1)

        IOFF=0
        IBEG=KST
        DO JGL=1,NDGENL

          IF( NONL(NPTRFLOFF+JGL,MY_REGION_EW) < 0.OR.&
             & NONL(NPTRFLOFF+JGL,MY_REGION_EW) > NDLON )THEN  
            WRITE(NULERR,'(" RADCBDY : NONL(NPTRFLOFF+JGL,",&
             & "MY_REGION_EW) BAD, JGL=",I4," MY_REGION_NS=",I4," MY_REGION_EW=",I4,&
             & " NONL(NPTRFLOFF+JGL,MY_REGION_EW)=",I4)')&
             & JGL, MY_REGION_NS, MY_REGION_EW, NONL(NPTRFLOFF+JGL,MY_REGION_EW)  
            CALL ABOR1(' **RADCBDY** NONL(NPTRFLOFF+JGL,'//'MY_REGION_EW) BAD')
          ENDIF

          IF( NONL(NPTRFLOFF+JGL,MY_REGION_EW) == 0 ) CYCLE

          IEND=IBEG+NONL(NPTRFLOFF+JGL,MY_REGION_EW)-1
          IMAX =NRIMAX (JGL,MY_REGION_EW)

          DO JWE=1,2
            IF( JWE == 1 )THEN
              ICRCV=NRCRCVW (JGL,JB,JA-MY_REGION_NS)
              ICOFF=NRCRCVWO(JGL,JB,JA-MY_REGION_NS)
            ELSE
              ICRCV=NRCRCVE (JGL,JB,JA-MY_REGION_NS)
              ICOFF=NRCRCVEO(JGL,JB,JA-MY_REGION_NS)
            ENDIF
            IRCV=IRCV+ICRCV
            DO JL=1,ICRCV
              JL1=JL+ICOFF
              IPOS=IPOS+1
              PBMU0(JL1,        JGL)=ZBUF(IPOS)
              IPOS=IPOS+1
              PBFRSOD(JL1,      JGL)=ZBUF(IPOS)
              IPOS=IPOS+1
              PBEMIT (JL1,      JGL)=ZBUF(IPOS)
              IPOS=IPOS+1
              PBSUDU (JL1,      JGL)=ZBUF(IPOS)
              IPOS=IPOS+1
              PBUVDF (JL1,      JGL)=ZBUF(IPOS)
              IPOS=IPOS+1
              PBPARF (JL1,      JGL)=ZBUF(IPOS)
              IPOS=IPOS+1
              PBPARCF(JL1,      JGL)=ZBUF(IPOS)
              IPOS=IPOS+1
              PBTINCF(JL1,      JGL)=ZBUF(IPOS)
              DO JK=1,KLEV+1
                IPOS=IPOS+1
                PBHTI (JL1, JK,JGL)=ZBUF(IPOS)
                IPOS=IPOS+1
                PBFRSO(JL1, JK,JGL)=ZBUF(IPOS)
                IPOS=IPOS+1
                PBFRTH(JL1, JK,JGL)=ZBUF(IPOS)
                IPOS=IPOS+1
                PBSWFC(JL1, JK,JGL)=ZBUF(IPOS)
                IPOS=IPOS+1
                PBLWFC(JL1, JK,JGL)=ZBUF(IPOS)
              ENDDO
            ENDDO
          ENDDO

          IOFF=IOFF+IMAX
          IBEG=IBEG+NONL(NPTRFLOFF+JGL,MY_REGION_EW)
        ENDDO
        IF( KEND /= IBEG-1 )THEN
          WRITE(NULERR,'(" RADCBDY At 2200 KEND /= IBEG-1, KEND=",&
           & I6," IBEG=",I6)') KEND,IBEG  
          CALL ABOR1(' **RADCBDY** At 2200 KEND /= IBEG-1')
        ENDIF
        IF( IPOS > IBUFLEN )THEN
          WRITE(NULERR,'(" RADCBDY At 2200 IPOS > IBUFLEN,IPOS=",&
           & I6," IBUFLEN=",I6)') IPOS,IBUFLEN  
          CALL ABOR1(' **RADCBDY** At 2200 IPOS > IBUFLEN')
        ENDIF
        IF( JJPASS == 1 )THEN
          IF( IRCV /= NRCRCVT(JB,JA-MY_REGION_NS) )THEN
            WRITE(NULERR,'(" RADCBDY At 2300 IRCV /= NRCRCVT",&
             & " IRCV=",I6," JA=",I3," JB=",I3,&
             & " NRCRCVT=",I6)')&
             & IRCV,JA,JB,NRCRCVT(JB,JA-MY_REGION_NS)  
            CALL ABOR1(' **RADCBDY** IRCV /= NRCRCVT')
          ENDIF
          IF( ILRECV /= IPOS )THEN
            WRITE(NULERR,'(" RADCBDY At 2300 ILRECV /= IPOS,",&
             & " ILRECV=",I6," JA=",I3," JB=",I3," IPOS=",I6)')&
             & ILRECV,JA,JB,IPOS  
            CALL ABOR1(' **RADCBDY** ILRECV /= IPOS')
          ENDIF
        ENDIF
      ENDIF
    ENDDO
  ENDDO
ENDDO

! Perform barrier synchronisation to guarantee all processors have
! completed communication

IF( NPROC > 1 )THEN
  CALL MPL_BARRIER(CDSTRING='RADCBDY:')
ENDIF

IF (LHOOK) CALL DR_HOOK('RADCBDY',1,ZHOOK_HANDLE)
END SUBROUTINE RADCBDY
