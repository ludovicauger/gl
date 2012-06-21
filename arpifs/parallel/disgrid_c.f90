      SUBROUTINE DISGRID_C(KIOPROC,KNUM,KIND,KGPTOT,PREAL)


      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NSTA     ,NONL     ,
     &            NPTRFRSTLAT,NFRSTLAT ,NLSTLAT
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTMX
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRINTLEV
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *DISGRID*  - SEND OR RECEIVE GRID-POINT DATA        

!     Purpose.
!     --------
!           ARPEGE file.

!**   Interface.
!     ----------
!        *CALL* *DISGRID_C(.....)*

!        Explicit arguments :
!        --------------------
!           - KIOPROC (INPUT) : IO processor number
!           - KNUM (INPUT) : ARPEGE field number
!           - KIND (INPUT) : 0 -> SEND
!                            1 -> RECV
!           - KGPTOT (INPUT) : dimension of PREAL
!           - PREAL [INPUT (krcv=0) / OUTPUT (krcv=1)] : grid point field

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        96-01-01 : Original
!        Modified : 97-12-08 R. El Khatib NPRINTLEV
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PREAL(KGPTOT)
      REAL ZFLD(NGPTOTMX)
      REAL ZFLDTMP(NGPTOT)

      IF (KIND.EQ.0) THEN

!     distribute field to nodes

        IPARAM = KNUM
        DO JB=1,NPRGPEW
          DO JA=1,NPRGPNS

            IGLOFF=NPTRFRSTLAT(JA)
            IGL1 = NFRSTLAT(JA)
            IGL2 = NLSTLAT(JA)

            IOFF=0
            IF (JA.GT.1) THEN
              IF ( NLSTLAT(JA-1).EQ.NFRSTLAT(JA) ) THEN
                ILAST=NLSTLAT(JA-1)-1
              ELSE
                ILAST=NLSTLAT(JA-1)
              ENDIF
              DO J=NFRSTLAT(1),ILAST
                IOFF=IOFF+NLOENG(J)
              ENDDO
            ENDIF

            ILEN=0
            ILOFF=0
            DO JGL=IGL1,IGL2
              DO JLON=1,NONL(IGLOFF+JGL-IGL1,JB)
                ZFLD(ILEN+JLON)=
     &          PREAL(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1)
              ENDDO
              ILEN=ILEN+NONL(IGLOFF+JGL-IGL1,JB)
              ILOFF=ILOFF+NLOENG(JGL)
            ENDDO

            IF (ILEN.GT.0) THEN
              CALL SET2PE(ISND,JA,JB,0,0)
              ISEND=NPRCIDS(ISND)
              ITAG=MTAGDISTGP+IPARAM*NPROC+ISND
              IF((NPROC.GT.1).AND.(ISEND.NE.MYPROC))THEN
                CALL MPE_SEND(ZFLD,ILEN,MREALT,ISEND,
     &                        ITAG,0,0,0,IERR)
                IF (IERR.LT.0) CALL ABOR1('DISGRID: ERROR IN MPE_SEND')
                IF (NPRINTLEV.EQ.2) THEN
                  WRITE(NULOUT,*) 'DISGRID : send gridpoint field',
     &                          ' to ',NPRCIDS(ISND),' with tag ',ITAG
                ENDIF
              ELSE
                DO JI=1,NGPTOT
                  ZFLDTMP(JI)=ZFLD(JI)
                ENDDO
              ENDIF
            ENDIF
          ENDDO
        ENDDO

!       Store data for current processor

        DO JI=1,NGPTOT
          PREAL(JI)=ZFLDTMP(JI)
        ENDDO

      ELSE

!     Receive field

        IPARAM=KNUM
        IF ( NGPTOT.GT.0 ) THEN
          ITAG=MTAGDISTGP+IPARAM*NPROC+MYPROC
          IF( NPROC.GT.1 )THEN
            CALL MPE_RECV(PREAL,NGPTOT,MREALT,KIOPROC,
     &                    ITAG,0,0,0,ILEN,ISENDER,ITAGR,IERR)
            IF (IERR.LT.0) CALL ABOR1('DISGRID: ERROR IN MPE_RECV')
            IF (NPRINTLEV.EQ.2) THEN
              WRITE(NULOUT,*) 'DISGRID : recv gridpoint field',
     &                      ' from ',ISENDER,' with tag ',ITAGR
            ENDIF
            IF ( ILEN.NE.NGPTOT ) THEN
              CALL ABOR1('DISGRID: INVALID RECEIVE MESSAGE LENGTH')
            ENDIF
          ENDIF
        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE DISGRID_C
