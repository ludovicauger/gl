SUBROUTINE DIWRGRID(KIOPROC,KNUM,KIND,KDIM,PREAL,LD_GATHERV)

!**** *DIWRGRID*  - SEND OR RECEIVE GRID-POINT DATA (OUTPUT)

!     Purpose.
!     --------
!           ARPEGE file.

!**   Interface.
!     ----------
!        *CALL* *DIWRGRID(.....)*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        The grid point fields of the model.

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Modified : 97-12-08 R. El Khatib NPRINTLEV
!        Modified : 98-03-13 VALPARAISO team
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - PREAL does not contain polar values any longer, and non polar
!            values are stored from its element 1 in all cases.
!          - removal of dummy argument LDWRMO.
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MYPROC   ,NSTA     ,NONL     ,&
 & NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NPRCIDS ,NGPSET2PE, &
 & M_BARRINC_DIWRGRID
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NGPTOTMX, NGPTOTL
USE YOMCT0   , ONLY : N_REGIONS ,N_REGIONS_NS ,NPRINTLEV
USE MPL_MODULE, ONLY: MPL_GATHERV, MPL_BARRIER, MPL_SEND, MPL_RECV
USE OML_MOD  , ONLY : OML_IN_PARALLEL

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIOPROC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIND 
REAL(KIND=JPRB),INTENT(INOUT)    :: PREAL(KDIM)
LOGICAL, INTENT(IN), OPTIONAL    :: LD_GATHERV

!     ------------------------------------------------------------------

LOGICAL                          :: LL_GATHERV
!REAL(KIND=JPRB) :: ZFLD(NGPTOTMX)
REAL(KIND=JPRB),ALLOCATABLE    :: ZFLD(:)
REAL(KIND=JPRB),ALLOCATABLE    :: ZREAL(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: IRECVCOUNTS(:)
INTEGER(KIND=JPIM),SAVE :: ICALLCNT = 0
INTEGER(KIND=JPIM) :: IBARRINC

INTEGER(KIND=JPIM) ::  IGL1, IGL2, IGLOFF, ILAST, ILEN, ILENB, ILOFF, IOFF, IRCV, &
     & J, JA, JB, JGL, JLON, IGPTOT, ITAG
CHARACTER(LEN=13), PARAMETER :: CLDIWRGRID(0:1) = (/'DIWRGRID>SEND','DIWRGRID<RECV'/)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK(CLDIWRGRID(KIND),0,ZHOOK_HANDLE)

LL_GATHERV = .FALSE.
IF (PRESENT(LD_GATHERV)) LL_GATHERV = LD_GATHERV
IBARRINC = M_BARRINC_DIWRGRID
ILEN = NGPTOT

IF (KIND == 0) THEN

!     send fields to output node  :  KIOPROC

   IF (LL_GATHERV) THEN
      CALL MPL_GATHERV(PREAL(1:ILEN),NPRCIDS(KIOPROC),&
           & CDSTRING='DIWRGRID>SEND:')
   ELSE
      IF (NGPTOT > 0) THEN
         ILEN=NGPTOT
         ITAG=MTAGDISTGP+KNUM
         IF(KIOPROC /= MYPROC)THEN
            CALL MPL_SEND(PREAL(1:ILEN),KDEST=NPRCIDS(KIOPROC),KTAG=ITAG, &
                 & CDSTRING='DIWRGRID:')  
            IF (NPRINTLEV == 2) THEN
               WRITE(NULOUT,*) 'DIWRGRID : send gridpoint field',&
                    & ' num ',KNUM,' from ',MYPROC,' to ',KIOPROC,&
                    & ' with tag ',ITAG  
            ENDIF
         ENDIF
      ENDIF
   ENDIF

ELSE IF (KIND == 1) THEN

!     KIOPROC receives gridpoint field

  ALLOCATE(IRECVCOUNTS(1:SUM(N_REGIONS(1:N_REGIONS_NS))))
  IRECVCOUNTS(:) = 0
  ALLOCATE(ZREAL(NGPTOT))
  ZREAL(1:NGPTOT) = PREAL(1:NGPTOT)

  ILENB = 0
  DO JA=1,N_REGIONS_NS
     DO JB=1,N_REGIONS(JA)
        IRCV=NGPSET2PE(JA,JB)
        IGPTOT = NGPTOTL(JA,JB)
        IRECVCOUNTS(IRCV) = IGPTOT
        IF (LL_GATHERV) THEN
           ILENB = ILENB + IGPTOT
        ELSE
           ILENB = MAX(ILENB, IGPTOT)
        ENDIF
     ENDDO
  ENDDO

  ALLOCATE(ZFLD(1:ILENB))

  IF (LL_GATHERV) THEN
     CALL MPL_GATHERV(PREAL(1:ILEN),NPRCIDS(KIOPROC),&
          & PRECVBUF=ZFLD, KRECVCOUNTS=IRECVCOUNTS, &
          & CDSTRING='DIWRGRID<RECV:')
  ENDIF

  DO JA=1,N_REGIONS_NS
    DO JB=1,N_REGIONS(JA)
      IRCV=NGPSET2PE(JA,JB)
      IGPTOT=IRECVCOUNTS(IRCV)

      IF (.not.LL_GATHERV) THEN
         IF (IRCV /= KIOPROC) THEN
            IF (IGPTOT > 0) THEN
               ITAG=MTAGDISTGP+KNUM
               CALL MPL_RECV(ZFLD(1:ILENB),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
                    & CDSTRING='DIWRGRID:')  
               IF (NPRINTLEV == 2) THEN
                  WRITE(NULOUT,*) 'DIWRGRID : recv gridpoint field',&
                       & ' num ',KNUM,' from ',IRCV,' to ',KIOPROC,&
                       & ' with tag ',ITAG
               ENDIF
            ENDIF
         ELSE
            DO J=1,NGPTOT
               ZFLD(J)=ZREAL(J)
            ENDDO
         ENDIF
      ENDIF

      IGLOFF=NPTRFRSTLAT(JA)
      IGL1  = NFRSTLAT(JA)
      IGL2  = NLSTLAT(JA)
      IOFF=0
      IF (JA > 1) THEN
        IF (NLSTLAT(JA-1) == NFRSTLAT(JA)) THEN
          ILAST=NLSTLAT(JA-1)-1
        ELSE
          ILAST=NLSTLAT(JA-1)
        ENDIF
        DO J=NFRSTLAT(1),ILAST
          IOFF=IOFF+NLOENG(J)
        ENDDO
      ENDIF
      IF (LL_GATHERV) THEN
         ILEN=SUM(IRECVCOUNTS(1:IRCV))-IGPTOT
      ELSE
         ILEN=0
      ENDIF
      ILOFF=0
      DO JGL=IGL1,IGL2
        DO JLON=1,NONL(IGLOFF+JGL-IGL1,JB)
          PREAL(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1)=&
           & ZFLD(ILEN+JLON)  
        ENDDO
        ILEN=ILEN+NONL(IGLOFF+JGL-IGL1,JB)
        ILOFF=ILOFF + NLOENG(JGL)
      ENDDO
    ENDDO
  ENDDO

  DEALLOCATE(ZFLD)
  DEALLOCATE(IRECVCOUNTS)
  DEALLOCATE(ZREAL)

ENDIF

IF (LL_GATHERV .AND. IBARRINC > 0) THEN
   !-- Stop flooding by preventing the "runaway" senders i.e. non-ROOTs
   !   in MPL_GATHERV() to get too much ahead of the ROOT-receiver
   IF (OML_IN_PARALLEL()) THEN
      CALL MPL_BARRIER(CDSTRING='DIWRGRID:')
   ELSE
      ICALLCNT = ICALLCNT + 1
      IF (MOD(ICALLCNT,IBARRINC) == 0) THEN
         CALL MPL_BARRIER(CDSTRING='DIWRGRID:')
         ICALLCNT = 0
      ENDIF
   ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK(CLDIWRGRID(KIND),1,ZHOOK_HANDLE)
END SUBROUTINE DIWRGRID
