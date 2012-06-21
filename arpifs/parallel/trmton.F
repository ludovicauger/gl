      SUBROUTINE TRMTON(KSEFRE,KNCMAX,KFLDSUR,PTAB)

!----------------------------------------------------------------------

!       Transposition of the buffer in the sense m to n coded for Trageo  

!     Author:
!     ------
!       Bouchaib Radi

!     Modifications.
!     --------------
!       Nettoyage et passage en MPE par V. SARAVANE : OCTOBRE 1995
!       Ajout de KSEFRE : J. F. Estrade : novembre 95
!       Doctorizing : M.hamrud,l.Isaksen : february 96
!-----------------------------------------------------------------------



      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NPROCM   ,MYSENDA  ,
     &            MYRECVA
      USE YOMCT0   , ONLY : NPRTRW
      USE YOMMPI   , ONLY : MREALT
      USE YOMLAP   , ONLY : NACM0
      USE YOMTAG   , ONLY : MTAGMN

      IMPLICIT LOGICAL (L)

      REAL PTAB(KFLDSUR,KSEFRE)
      REAL ZBUF(KFLDSUR+KSEFRE)

      IBFLEN = KFLDSUR+KSEFRE

      DO JJPROC=1,NPRTRW-1

        ISEND = MYSENDA(JJPROC)

! Transpose data used on local processor

        IPOS = 0
        DO JM = 0,KNCMAX
          IF (NPROCM(JM) .EQ. MYPROC) THEN
            DO JN=JM,KNCMAX
              IF (NPROCM(JN) .EQ. ISEND) THEN
                IF(JM .EQ. 0) THEN
                  DO JFL=1,KFLDSUR
                    IPOS = IPOS+1
                    ZBUF(IPOS) = PTAB(JFL,NACM0(0)+JN*2)
                  ENDDO
                ELSE 
                  DO JFL=1,KFLDSUR
                    ISP = NACM0(JM)+(JN-JM)*2
                    IPOS = IPOS+1
                    ZBUF(IPOS) = PTAB(JFL,ISP)
                    IPOS = IPOS + 1
                    ZBUF(IPOS) = PTAB(JFL,ISP+1)
                  ENDDO
                ENDIF
              ENDIF
            ENDDO
          ENDIF
        ENDDO

! Send message (if not empty)

        IF (IPOS.GT.0) THEN
          IF (IPOS.GT.IBFLEN) CALL ABOR1(
     &       ' TRMTON : MESSAGE LONGER THAN IBFLEN')
          CALL MPE_SEND(ZBUF,IPOS,MREALT,NPRCIDS(ISEND),MTAGMN,
     &                  0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' TRMTON : ERROR IN MPE_SEND')
        ENDIF

! Receive message (if not empty)

        IRECV = MYRECVA(JJPROC)
        CALL MPE_RECV(ZBUF,IBFLEN,MREALT,NPRCIDS(IRECV),MTAGMN,0,0,0,
     &                ILRECV,IRECD,ITAG,IERR)
        IF (IERR.LT.0) CALL ABOR1(' TRMTON : ERROR IN MPE_RECV')

! Copy data from global buffer

        IPOS = 0
        DO JM=0,KNCMAX
          IF (NPROCM(JM) .EQ. MYPROC ) THEN
            DO JN=0,JM
              IF (NPROCM(JN) .EQ. IRECV) THEN
                IF (JN .EQ. 0) THEN
                  DO JFL=1,KFLDSUR
                    IPOS = IPOS +1
                    PTAB(JFL,NACM0(0)+2*JM) = ZBUF(IPOS)
                  ENDDO
                ELSE
                  DO JFL=1,KFLDSUR
                    ISP=NACM0(JN)+(JM-JN)*2
                    IPOS = IPOS+1
                    PTAB(JFL,ISP) = ZBUF(IPOS)
                    IPOS = IPOS+1
                    PTAB(JFL,ISP+1) = ZBUF(IPOS)
                  ENDDO
                ENDIF
              ENDIF
            ENDDO
          ENDIF
        ENDDO

        IF(ILRECV.NE.IPOS) THEN
          CALL ABOR1('TRMTON: RECEIVED MESSAGE LENGTH DOES NOT MATCH')
        ENDIF

      ENDDO

      END SUBROUTINE TRMTON

