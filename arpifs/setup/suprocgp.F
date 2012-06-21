      SUBROUTINE SUPROCGP(KPROCGP)

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPRGPNS  ,NPRGPEW
      USE YOMDIM   , ONLY : NDGLG
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOTG
      USE YOMMP    , ONLY : NSTA     ,NONL     ,NFRSTLAT ,NLSTLAT  ,
     &          NPTRFRSTLAT, NPTRLSTLAT

#ifdef DOC

!**** *SUPROCGP*  - Setup processor number - Fullpos

!     PURPOSE.
!     --------
!        To initialize the array telling for each model point which 
!        processor treats this point

!**   INTERFACE.
!     ----------
!       *CALL* *SUPROCGP*

!        EXPLICIT ARGUMENTS
!        --------------------
!         OUTPUT : 
          KPROCGP : processor number corresponding to each point

!        IMPLICIT ARGUMENTS
!        --------------------
!        See module above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       None

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        ???

!     MODIFICATIONS.
!     --------------
!        Original     : ??? 
!        R. El Khatib : 98-10-06 Cleanups
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(OUT) :: KPROCGP(NGPTOTG)

!     IGPTOTL : Number of model points in each processor

      INTEGER IGPTOTL(NPRGPNS,NPRGPEW)

!-----------------------------------------------------------------------


!     1. Number of model points in each processor
!        ----------------------------------------

      IGPTOTT = 0
      DO JA=1,NPRGPNS
        DO JB=1,NPRGPEW
          IGPTOT=0
          DO JGL=NPTRFRSTLAT(JA),NPTRLSTLAT(JA)
            IGPTOT=IGPTOT+NONL(JGL,JB)
          ENDDO
          IGPTOTL(JA,JB)=IGPTOT
          IGPTOTT=IGPTOTT + IGPTOTL(JA,JB)
        ENDDO
      ENDDO
      IF (IGPTOTT .NE. NGPTOTG) THEN
        WRITE(NULOUT,*) 'SUPROCGP : NGPTOTG = ',NGPTOTG
        WRITE(NULOUT,*) 'SUPROCGP : IGPTOTT = ',IGPTOTT
        CALL ABOR1('SUPROCGP : IGPTOTT .NE. NGPTOTG ! ')
      ENDIF


!     2. Processor number each model point belongs
!        -----------------------------------------

      IF (NPRGPEW.EQ.1) THEN

!       Optimised initialization of array KPROCGP :
        IFRSTGP=1
        DO JA=1,NPRGPNS
          DO JB=1,NPRGPEW
            CALL SET2PE(IPROC,JA,JB,0,0)
            ILASTGP=IFRSTGP + IGPTOTL(JA,JB) - 1
            DO JGP=IFRSTGP,ILASTGP
              KPROCGP(JGP)=IPROC
            ENDDO
            IFRSTGP=ILASTGP+1
          ENDDO
        ENDDO

      ELSE      ! NPRGPEW test

!       General case when NPRGPEW > 1
        IROF = 1
        DO JGLG = 1,NDGLG
          DO JLONG = 1,NLOENG(JGLG)

!           find first a-set
            IASET=1
            DO JA=1,NPRGPNS
              IGLOFF=NPTRFRSTLAT(JA)
              IF (JA.GT.1) THEN
                IF (NLSTLAT(JA-1).EQ.NFRSTLAT(JA)) THEN
                  IFIRST=NLSTLAT(JA-1)
                  IF (JGLG.GT.IFIRST) THEN
                    IASET=JA
                  ELSEIF (JGLG.EQ.IFIRST) THEN
                    DO JB=1,NPRGPEW
                      IF (NONL(IGLOFF,JB).GT.0.AND.
     &                    NSTA(IGLOFF,JB).LE.JLONG) THEN
                        IASET=JA
                      ENDIF
                    ENDDO
                  ENDIF
                ELSE
                  IFIRST=NLSTLAT(JA-1)+1
                  IF (JGLG.GE.IFIRST) THEN
                    IASET=JA
                  ENDIF
                ENDIF
              ENDIF
            ENDDO

!           Then find the b-set
            IBSET=-999
            IGLOFF=NPTRFRSTLAT(IASET)
            IGL1  =NFRSTLAT(IASET)
            IGL2  =NLSTLAT (IASET)
            DO JGLA=IGL1,IGL2
              IF (JGLA.EQ.JGLG) THEN
                IGLL=JGLA-IGL1+IGLOFF
                DO JB=1,NPRGPEW
                  IST=NSTA(IGLL,JB)
                  IEND=NSTA(IGLL,JB)+NONL(IGLL,JB)-1
                  IF (JLONG.GE.IST.AND.JLONG.LE.IEND) THEN
                    IBSET=JB
                  ENDIF
                ENDDO
              ENDIF
            ENDDO

!           Test the validity and setup
            IF (IASET.LE.0.OR.IASET.GT.NPRGPNS.OR.
     &          IBSET.LE.0.OR.IBSET.GT.NPRGPEW) THEN
              WRITE(NULOUT,*) 'ERROR COMPUTING KPROCGP'
              CALL ABOR1('SUPROCGP : ABOR1 CALLED')
            ELSE
              CALL SET2PE(IPROC,IASET,IBSET,0,0)
              KPROCGP(IROF) = IPROC
              IROF = IROF+1
            ENDIF

          ENDDO
        ENDDO

      ENDIF


      RETURN
      END SUBROUTINE SUPROCGP
