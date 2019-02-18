SUBROUTINE SBDIACOV(PCOV,KDIM,NFLEV,NSMAX,NDGL,PPDELTAX,            &
                   & JLOGMAX,KINTLEV,KINTL,CDTIT,CDTAG) 
!
!          diagnose a set of vertical covariances=f(n)
!          where n is the total wave number, usually noted kstar.
!
!        kintlev(klev) = a list of levels at which to produce cross-sections.
!                cdtit = comment string for the cov matrix
!                cdtag = short string to name output files
!        if kdim>nflev we assume index nflev+1 is the ln of surf pressure.
!
!        Author : F. Bouttier ECMWF Oct 96     upgraded Apr 97
!        Modification: 98-03-03 L. Berre: adaptation to ALADIN
!                      18-12-11 W. Khalfaoui: Bug fix of overwritting of ps files (psu,ps) 
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMFESTAT, ONLY : NULOUT
IMPLICIT NONE
!
REAL(KIND=JPRB) :: PPL
! new array for logarithmic plot
INTEGER(KIND=JPIM) :: KDIM,NFLEV,NSMAX,NDGL,JLOGMAX
REAL(KIND=JPRB) :: PCOVLOG(KDIM,KDIM,0:JLOGMAX)

INTEGER(KIND=JPIM),PARAMETER :: JPLUN=67
REAL(KIND=JPRB) :: PCOV(KDIM,KDIM,0:NSMAX)
REAL(KIND=JPRB) :: ZCORSP(0:NSMAX),ZVAR
REAL(KIND=JPRB) :: ZPP(NFLEV,NFLEV)
INTEGER(KIND=JPIM) :: KINTL,KINTLEV(NFLEV)
INTEGER(KIND=JPIM) :: NSDIAG
CHARACTER(LEN=*) :: CDTIT,CDTAG
CHARACTER(LEN=2) :: CLEV
CHARACTER(LEN=20) :: CFILE
INTEGER(KIND=JPIM) :: IK,IL,JJ,JK,JL,JLOG,JN
REAL(KIND=JPRB) :: PPDELTAX,ZLSC,ZUNIT,ZVARP,ZVARLAP,ZZZ

! new variables for the length scales calculations
REAL(KIND=JPRB) :: PCOVLAP(0:NSMAX)
REAL(KIND=JPRB) :: ZK
CHARACTER(LEN=3)  :: ZCDTAGPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!     ccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
IF (LHOOK) CALL DR_HOOK('SBDIACOV',0,ZHOOK_HANDLE)
NSDIAG=NSMAX
!
PPL=NDGL*PPDELTAX/1000.0_JPRB
!
!        0. Calculate 3D-logarithmic arrays
!
PRINT*,'!PB sbdiacov : jlogmax : ',jlogmax
DO JLOG=0,JLOGMAX
  ZK=EXP(JLOG/10.0_JPRB)
  IK=INT(ZK)
PRINT*,'!PB sbdiacov : jlog, ik, nsmax : ',jlog,ik,nsmax
  IF (IK < NSMAX) THEN
    PCOVLOG(:,:,JLOG)= (IK+1-ZK) * PCOV(:,:,IK  ) +               &
                        & (ZK-IK)   * PCOV(:,:,IK+1) 
  ELSE
    PCOVLOG(:,:,JLOG)= PCOV(:,:,IK)
  ENDIF
ENDDO

!
!        1. Plot spectral average of vertical correlations
!

DO JJ=1,NFLEV
  DO JK=1,NFLEV
    ZPP(JJ,JK)=SUM(PCOV(JJ,JK,:))
    PRINT*,' jj jk zpp ',jj,jk,zpp(jj,jk)
   ENDDO
ENDDO
CFILE='cor'//cdtag//'.xy'
PRINT*,'   write average vertical correls on file ',cfile
OPEN(JPLUN,FILE=CFILE)
WRITE(JPLUN,*) NFLEV,NFLEV,1,1,NFLEV,NFLEV
WRITE(JPLUN,*) ' ''model level'',''model level'', ',              &
                & ' ''average ',CDTIT,' cors''' 
DO JJ=1,NFLEV
  WRITE(JPLUN,*) (ZPP(JJ,JK)/                                     &
            & SQRT(ZPP(JJ,JJ)*ZPP(JK,JK)),JK=NFLEV,1,-1) 
ENDDO
CLOSE(JPLUN)

!
!        1.5. Plot vertical standard deviation profile
!
CFILE='stdav'//cdtag//'.y'
PRINT*,'   write total vert stdev profile on ',cfile
OPEN(JPLUN,FILE=CFILE)
WRITE(JPLUN,*) ' ''model level'','' standard dev '' '
WRITE(JPLUN,*) ' ''vert stdev profile of ',CDTIT,''' '
DO JL=1,NFLEV
  WRITE(JPLUN,FMT='(I4,2X,G15.6)')                                &
             & JL,SQRT(ZPP(JL,JL)) 
ENDDO
CLOSE(JPLUN)
IF(KDIM==NFLEV+1)THEN
  PRINT*,' Ps stdev (hPa):',                                      &
          & SQRT(SUM(PCOV(NFLEV+1,NFLEV+1,:)) )*1013.0_JPRB 
ENDIF
!
!        1.75. Plot length scale profile
!

CFILE='lsc'//cdtag//'.y'
PRINT*,'   write length scale profile on ',cfile
OPEN(JPLUN,FILE=CFILE)
WRITE(JPLUN,*) ' '' Model level '','' Length scale (km)'' '
WRITE(JPLUN,*) ' ''length scale profile of ',CDTIT,''' '
DO JL=1,NFLEV

  ZVAR=2.0_JPRB*SUM(PCOV(JL,JL,:))

  DO JN=0,NSMAX
    PCOVLAP(JN)= (REAL(JN,KIND=JPRB)**2) * PCOV(JL,JL,JN)
  ENDDO

  ZVARLAP=SUM(PCOVLAP(:))

  ZLSC = ( (2.0_JPRB*NSMAX+2.0_JPRB)*PPDELTAX/(4.0_JPRB*ASIN(1.0_JPRB)) )     &
        & * SQRT(ZVAR/ZVARLAP) 

  WRITE(JPLUN,FMT='(I4,2X,G15.6)')                                &
             & JL,ZLSC 
ENDDO

IF(KDIM==NFLEV+1)THEN
  ZVAR=2.0_JPRB*SUM(PCOV(NFLEV+1,NFLEV+1,:))
  DO JN=0,NSMAX
    PCOVLAP(JN)= (REAL(JN,KIND=JPRB)**2) * PCOV(NFLEV+1,NFLEV+1,JN)
  ENDDO
  ZVARLAP=SUM(PCOVLAP(:))
  ZLSC = ( (2.0_JPRB*NSMAX+2.0_JPRB)*PPDELTAX/(4.0_JPRB*ASIN(1.0_JPRB)) )     &
        & * SQRT(ZVAR/ZVARLAP) 
  WRITE(JPLUN,FMT='(I4,2X,G15.6)')                                &
             & NFLEV,ZLSC 
ENDIF

CLOSE(JPLUN)

!
!
!        2. Plot standard error spectral and vertical distribution
!
CFILE='stdev'//cdtag//'.xy'
PRINT*,'   write standard errors on file ',cfile
OPEN(JPLUN,FILE=CFILE)
WRITE(JPLUN,*) NSMAX+1,NFLEV,0,1,NSMAX,NFLEV
IF((CDTAG=='v').OR.(CDTAG=='d').OR.(CDTAG=='du'))THEN
  ZUNIT=1.E-6_JPRB
  WRITE(JPLUN,*) ' ''wavenumber n'',''model level'', ',           &
                & ' ''',CDTIT,' stdev/1.E-6''' 
ELSE
  IF((CDTAG=='q').OR.(CDTAG=='qu'))THEN
    ZUNIT=1.E-5_JPRB
    WRITE(JPLUN,*) ' ''wavenumber n'',''model level'', ',         &
                & ' ''',CDTIT,' stdev/1.E-5''' 
  ELSE
    ZUNIT=1.0_JPRB
    WRITE(JPLUN,*) ' ''wavenumber n'',''model level'', ',         &
                & ' ''',CDTIT,' stdev''' 
  ENDIF
ENDIF
DO JJ=1,NFLEV
  WRITE(JPLUN,*) (SQRT(PCOV(JJ,JJ,JN))/ZUNIT,JN=0,NSMAX)
ENDDO
CLOSE(JPLUN)

!
!        2.75 Plot standard error spectral and vertical distribution
!             as a function of logarithmic horizontal scale
!
CFILE='stdevlog'//cdtag//'.xy'
PRINT*,'   write standard errors on file ',cfile
OPEN(JPLUN,FILE=CFILE)
WRITE(JPLUN,*) JLOGMAX+1,NFLEV,                                   &
                 & PPL/4.0_JPRB,1,PPL/(4.0_JPRB*EXP(JLOGMAX/10.0_JPRB)),NFLEV 
IF((CDTAG=='v').OR.(CDTAG=='d').OR.(CDTAG=='du'))THEN
  ZUNIT=1.E-6_JPRB
  WRITE(JPLUN,*) ' ''horizontal scale in km'',''model level'', ', &
                & ' ''',CDTIT,' stdev/1.E-6''' 
ELSE
  IF((CDTAG=='q').OR.(CDTAG=='qu'))THEN
    ZUNIT=1.E-5_JPRB
    WRITE(JPLUN,*) ' ''wavenumber n'',''model level'', ',         &
                & ' ''',CDTIT,' stdev/1.E-5''' 
  ELSE
    ZUNIT=1.0_JPRB
    WRITE(JPLUN,*) ' ''wavenumber n'',''model level'', ',         &
                & ' ''',CDTIT,' stdev''' 
  ENDIF
ENDIF
DO JJ=1,NFLEV
  WRITE(JPLUN,*) (SQRT(PCOVLOG(JJ,JJ,JN))/ZUNIT,JN=0,JLOGMAX)
ENDDO
CLOSE(JPLUN)


!
!         3. Plot cross-sections of scale-dependent vertical correlations
!

DO JL=1,KINTL
  IL=KINTLEV(JL)
  WRITE(CLEV,FMT='(I2.2)') IL
  CFILE='cor'//cdtag//clev//'.xy'
  PRINT*,'   write correls with lev ',clev,', file ',cfile
  OPEN(JPLUN,FILE=CFILE)
  WRITE(JPLUN,*) NSMAX+1,NFLEV,0,1,NSMAX,NFLEV
  WRITE(JPLUN,*) ' ''wavenumber n'',''model level'', ',           &
                  & ' ''',CDTIT,' cors at lev ',CLEV,'''' 
  DO JJ=1,NFLEV
    WRITE(JPLUN,*) (PCOV(JJ,IL,JN)/                               &
       & MAX(TINY(ZZZ),SQRT(PCOV(JJ,JJ,JN)                           &
           & *PCOV(IL,IL,JN))),JN=0,NSMAX) 
  ENDDO
  CLOSE(JPLUN)
ENDDO
!

!
!         3.75.1 Plot cross-sections of logarithmic
!                scale-dependent vertical correlations
!

!
DO JL=1,KINTL
  IL=KINTLEV(JL)
  WRITE(CLEV,FMT='(I2.2)') IL
  CFILE='corlog'//cdtag//clev//'.xy'
  PRINT*,'   write correls with lev ',clev,', file ',cfile
  OPEN(JPLUN,FILE=CFILE)
  WRITE(JPLUN,*) JLOGMAX+1,NFLEV,                                 &
            & PPL/4.0_JPRB,1,PPL/(4.0_JPRB*EXP(JLOGMAX/10.0_JPRB)),NFLEV 
  WRITE(JPLUN,*) ' ''horizontal scale in km'',''model level'', ', &
            & ' ''',CDTIT,' cors at lev ',CLEV,'''' 
  DO JJ=1,NFLEV
    WRITE(JPLUN,*) (PCOVLOG(JJ,IL,JN)/                            &
            & MAX(TINY(ZZZ),SQRT(PCOVLOG(JJ,JJ,JN)                   &
               & *PCOVLOG(IL,IL,JN))),JN=0,JLOGMAX) 
  ENDDO
  CLOSE(JPLUN)
ENDDO

!
!       4. Plot Ps info if applicable (convert from lnps to ps)
!
IF(KDIM==NFLEV+1)THEN
  IF( CDTAG=='t') THEN
    ZCDTAGPS='ps'
  ELSEIF (CDTAG=='tu') THEN
    ZCDTAGPS='psu'
  ENDIF
  CFILE='stdev'//TRIM(ZCDTAGPS)//'.y'
  PRINT*,'   write Ps (not lnPs) stdevs on file ',cfile
  OPEN(JPLUN,FILE=CFILE)
  DO JN=0,NSMAX
    WRITE(JPLUN,*) JN,1013.0_JPRB*SQRT(PCOV(NFLEV+1,NFLEV+1,JN))
  ENDDO
  CLOSE(JPLUN)
!
  CFILE='cor'//TRIM(ZCDTAGPS)//'.y'
  PRINT*,'   write average T,Ps correls on file ',cfile
  OPEN(JPLUN,FILE=CFILE)
  WRITE(JPLUN,*) ' ''L27 model level'','' correlation '' '
  WRITE(JPLUN,*) ' ''average (T,ps) correlations'' '
  ZVARP=SUM(PCOV(NFLEV+1,NFLEV+1,:))
  DO JL=1,NFLEV
    WRITE(JPLUN,*) JL,SUM(PCOV(JL,NFLEV+1,:))/                    &
                 & SQRT(SUM(PCOV(JL,JL,:))*ZVARP) 
  ENDDO
  CLOSE(JPLUN)
!
  CFILE='cor'//TRIM(ZCDTAGPS)//'.xy'
  PRINT*,'    write T,Ps correls on file ',cfile
  OPEN(JPLUN,FILE=CFILE)
  WRITE(JPLUN,*) NSMAX+1,NFLEV,0,1,NSMAX,NFLEV
  WRITE(JPLUN,*) ' ''wavenumber n'',''model level'', ',           &
                  & ' ''T,ps cors''' 
  DO JJ=1,NFLEV
    WRITE(JPLUN,*) (PCOV(JJ,NFLEV+1,MAX(JN,1))/                   &
      & MAX(TINY(ZZZ),SQRT(PCOV(JJ,JJ,MAX(JN,1))                     &
           & *PCOV(NFLEV+1,NFLEV+1,MAX(JN,1)))),JN=0,NSMAX) 
  ENDDO
  CLOSE(JPLUN)
ENDIF
!
!        5. Plot horizontal variance spectra
!
!            5.1 Horizontal variance spectra at selected levels
!                as a function of kstar
!

DO JL=1,KINTL
  IL=KINTLEV(JL)
  WRITE(CLEV,FMT='(I2.2)') IL
  ZCORSP(:)=0.0_JPRB
  ZCORSP(0:MIN(NSMAX,NSDIAG))=PCOV(IL,IL,0:MIN(NSMAX,NSDIAG))
!
!cf no rescaling by total variance
!       zvar=sum(zcorsp(:))
  ZVAR=1._JPRB
!
!         convert variance spectrum into representation of correlation
  DO JN=0,NSDIAG
    ZCORSP(JN)=ZCORSP(JN)/ZVAR
  ENDDO
  WRITE(CLEV,FMT='(I2.2)') IL

  CFILE='varsp'//cdtag//clev//'.y'
  PRINT*,'   write horiz spec correl at lev ',clev,', file ',cfile
  OPEN(JPLUN,FILE=CFILE)
  DO JN=0,NSMAX
    WRITE(JPLUN,*) JN,ZCORSP(JN)
  ENDDO
  CLOSE(JPLUN)
ENDDO

!
!c         5.2 Horizontal variance spectra for ps if applicable
!
IF(KDIM==NFLEV+1)THEN
  ZCORSP(:)=0.0_JPRB
  ZCORSP(0:MIN(NSMAX,NSDIAG))=                                    &
       & PCOV(NFLEV+1,NFLEV+1,0:MIN(NSMAX,NSDIAG)) 
!
!cf no rescaling by total variance
!       zvar=sum(zcorsp(:))
  ZVAR=1.0_JPRB
!
!         convert variance spectrum into representation of correlation
  DO JN=0,NSDIAG
    ZCORSP(JN)=ZCORSP(JN)/ZVAR
  ENDDO
  IF( CDTAG=='t') THEN
    ZCDTAGPS='ps'
  ELSEIF (CDTAG=='tu') THEN
    ZCDTAGPS='psu'
  ENDIF
  CFILE='varsp'//TRIM(ZCDTAGPS)//'.y'
  PRINT*,'   write spec ps horiz correl on file ',cfile
  OPEN(JPLUN,FILE=CFILE)
  DO JN=0,NSMAX
    WRITE(JPLUN,*) JN,ZCORSP(JN)
  ENDDO
  CLOSE(JPLUN)

ENDIF
!
IF (LHOOK) CALL DR_HOOK('SBDIACOV',1,ZHOOK_HANDLE)
END SUBROUTINE SBDIACOV
