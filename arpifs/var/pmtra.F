      SUBROUTINE PMTRA

!      *PMTRA*  - Compute trajectory for Local Predictability Model.

!     Purpose.
!     --------
!           Compute trajectory for Local Predictability Model.

!     Interface.
!     ----------
!        *CALL* *PMTRA*

!        Explicit arguments :
!        --------------------
!         None.

!        Implicit arguments :
!        --------------------
!         PARDIM
!         YOMDIM
!         YOMCVA
!         YOMCT0
!         YOMLUN

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup and Rachid Sebbari  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-09-30
!     ------------------------------------------------------------------
!     --------------

      USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   ,NSPEC2   ,NS3D     ,NS2D
      USE YOMCT0   , ONLY : NSTART
      USE YOMNMIA  , ONLY : NITNMI
      USE YOMSPT   , ONLY : SPECTRAJ
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMPM3A  , ONLY : NTINC    ,CCFILE   ,LRTRJ    ,NFIC
      USE YOMVWRK  , ONLY : NPCKFTR  ,NEXPBTR

      IMPLICIT LOGICAL (L)


      LOGICAL LLEX,LLSTOP
      REAL ZSP3 (NFLSUR,NSPEC2,NS3D,NSTART-NITNMI:NTINC)
      REAL ZZSP3(NFLSUR,NSEFRE,NS3D,NSTART-NITNMI:NTINC)
      REAL ZSP2 (       NSPEC2,NS2D,NSTART-NITNMI:NTINC)
      REAL ZZSP2(       NSEFRE,NS2D,NSTART-NITNMI:NTINC)
      REAL,ALLOCATABLE :: ZSPECBUF(:)
      REAL ZSPA3(NFLSUR,NSPEC2,NS3D)
      REAL ZSPA2(       NSPEC2,NS2D)

      INTERFACE
#include "fillb.h"
      END INTERFACE

      ALLOCATE (ZSPECBUF(SIZE(SPA3)+SIZE(SPA2)))
      CALL SU2YOM
      CALL SUALLT

      IF (LRTRJ) THEN
        WRITE(0,*) '      '
        WRITE(0,*) ' LPM ----------> Read trajectory '
        WRITE(0,*) '      '

        CALL SUINIF(0)
        CALL CNMI

        IDEB=NSTART-NITNMI
        ILEC=0
        ISTOP=NTINC
        LLSTOP=.FALSE.
        DO IFIC=1,NFIC

          INQUIRE (FILE=CCFILE(IFIC),EXIST=LLEX)
          IF (.NOT.LLEX) THEN
            LLSTOP=.TRUE.
            WRITE(0,*) 'File : ',CCFILE(IFIC),'   does not exist !'
          ELSE   
            OPEN(UNIT=45,FILE=CCFILE(IFIC),FORM='UNFORMATTED')

!           Read trajectory fields

            READ(45) ZZSP3 
            READ(45) ZZSP2
            DO JLSUR=1,NFLSUR
              DO JSD=1,NS3D
                DO JSTA=NSTART-NITNMI,NTINC
                  DO JSP=1,NSEFRE
                    ZSP3(JLSUR,NSPINDX(JSP),JSD,JSTA)=ZZSP3(JLSUR,JSP,
     &               JSD,JSTA)
                  ENDDO
                ENDDO
              ENDDO
            ENDDO
            DO JSD=1,NS2D
              DO JSTA=NSTART-NITNMI,NTINC
                DO JSP=1,NSEFRE
                  ZSP2(NSPINDX(JSP),JSD,JSTA)=ZZSP2(JSP,JSD,JSTA) 
                ENDDO
              ENDDO
            ENDDO           
            
            DO JSTEP=IDEB,ISTOP
              ISTEP=JSTEP+ILEC
              DO JVAR=1,NS3D
                DO JNM=1,NSPEC2
                  DO JLEV=1,NFLSUR
                    ZSPA3(JLEV,JNM,JVAR)=ZSP3(JLEV,JNM,JVAR,JSTEP)
                  ENDDO
                ENDDO
              ENDDO

              DO JVAR=1,NS2D
                DO JNM=1,NSPEC2
                  ZSPA2(JNM,JVAR)=ZSP2(JNM,JVAR,JSTEP)
                ENDDO
              ENDDO
              IS3 = SIZE(ZSPA3)
              IS2 = SIZE(ZSPA2)
              IS  = IS2+IS3
              ZSPECBUF(1:IS3) = RESHAPE(ZSPA3,SHAPE(ZSPECBUF(1:IS3)))
              ZSPECBUF(IS3+1:IS) =
     &         RESHAPE(ZSPA2,SHAPE(ZSPECBUF(IS3+1:IS)))
              ISTA = 1
              CALL FILLB(IS,ZSPECBUF,SPECTRAJ(:,ISTEP,1),
     &         IS,ISTA,NPCKFTR,NEXPBTR)
            ENDDO

!         Close file                            

            CLOSE(45)   
            WRITE(0,*) 'Reading of file : ',CCFILE(IFIC),' ok '
     &    ,IDEB+ILEC,' ',ISTOP+ILEC
          ENDIF
          ILEC = ISTOP + ILEC
          WRITE(0,*) 'ILEC : ',ILEC
          IDEB=0
!        ISTOP=ISTOP+NTINC

        ENDDO
        IF (LLSTOP) THEN
          WRITE(0,*) '  '
          WRITE(0,*) 'Trajectory is not complete !'
          WRITE(0,*)
          STOP
        ENDIF   

      ELSE
        WRITE(0,*) '      '
        WRITE(0,*) ' LPM ----------> Build trajectory '
        WRITE(0,*) '      '


        CALL SUINIF(0)

!        ********** WARNING this is not clean  *************

!           SUCONINI initialise a state of rest without orographie !!!!

!                   CALL SUCONINI
!                   WRITE(0,*) ' SUCONINI !'
!                   WRITE(6,*) ' SUCONINI !'

!        ********* End of warning area  *******************

        CALL CNT3

      ENDIF
      DEALLOCATE (ZSPECBUF)

      RETURN
      END SUBROUTINE PMTRA
