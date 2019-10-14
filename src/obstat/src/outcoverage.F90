subroutine outcoverage(jd,IGsensor,chst,isonde_type)

!    Produce ascii files to feed Antonio's data coverage plotting
!    Initial: 200911  Mohamed DAHOUI

use msgpass
use globvar
use obsdata
use statsoft
use bufrcodes
use general


implicit none

integer, intent(in) :: jd, IGsensor, isonde_type
character(LEN=10), intent(in) :: chst
logical :: lactive,lpassive,lrejected,lbklisted,lundef

integer :: IGsat, iobstype, isubtype, icodetype
integer :: iunit_coverage=680, iunit_coverage_used=681, coverage_obstype,coverage_obstype_subtype,comp_method
integer :: iactive,ipassive,irejected,ibklisted,istatus
real    :: qc_pge
character(LEN=10)  :: coverage_type
character(LEN=10) :: amv_comp_method

logical lcoverage_used

iunit_coverage=6800+myproc
iunit_coverage_used=6810+myproc

if (mfbk(jd,idsta)==nindef) then
  lundef=.true.  ! protect against obs that do not have a status
else
  lundef=.false.
  istatus=mfbk(jd,idsta)
  lactive=  btest(istatus,31-30)
  lpassive= btest(istatus,31-29)
  lrejected=btest(istatus,31-28)
  lbklisted=btest(istatus,31-27)
endif


if (lactive) then
  iactive=1
else
  iactive=0
endif
if (lpassive) then
  ipassive=1
else
  ipassive=0
endif
if (lrejected) then
  irejected=1
else
  irejected=0
endif
if (lbklisted) then
  ibklisted=1
else
  ibklisted=0
endif


Iobstype=-1
If (iobtyp/=nindef) Iobstype=mfbk(jd,iobtyp)

isubtype=-1
If (iobsubtyp/=nindef) isubtype=mfbk(jd,iobsubtyp)

icodetype=-1
If (irtyp/=nindef) icodetype=mfbk(jd,irtyp)



IGsat=-1
if (ireporttype/=nindef) then
 IGsat=mfbk(jd,ireporttype)
 if (istid/=nindef) IGsat=mfbk(jd,istid)
else
 read(chst,fmt='(i8)',err=995) IGsat
endif
995 continue

  if ( isubtype == 206 ) then
         coverage_type="RESAT"
         lcoverage_used=.true.
         coverage_obstype=206
         icodetype=206
  elseif ( any(icodetype == (/88,89,90/)) .and. mfbk(jd,irins) /= 99999 ) then
         coverage_type="AMV"
         lcoverage_used=.true.
         coverage_obstype=3
  elseif ( any(icodetype == (/122,139,301,302/)) ) then
         coverage_type="SCATT"
         lcoverage_used=.true.
         coverage_obstype=9
         if (IGsat==9005) IGsat=4
         if (IGsat==9007) IGsat=3
  elseif ( icodetype == 250 ) then
         coverage_type="GPSRO"
         lcoverage_used=.true.
         coverage_obstype=10
  elseif ( icodetype == 210 .and. IGsensor == 0 ) then
         coverage_type="HIRS"
         lcoverage_used=.true.
         coverage_obstype=7
  elseif ( icodetype == 210 .and. IGsensor == 11 ) then
         coverage_type="AIRS"
         lcoverage_used=.true.
         coverage_obstype=7
  elseif ( icodetype == 210 .and. IGsensor == 16 ) then
         coverage_type="IASI"
         lcoverage_used=.true.
         coverage_obstype=7
  elseif ( icodetype == 210 .and. IGsensor == 27 ) then
         coverage_type="CRIS"
         lcoverage_used=.true.
         coverage_obstype=7
  elseif ( icodetype == 210 .and. IGsensor == 3 ) then
         coverage_type="AMSUA"
         lcoverage_used=.true.
         coverage_obstype=7
  elseif ( icodetype == 210 .and. IGsensor == 19 ) then
         coverage_type="ATMS"
         lcoverage_used=.true.
         coverage_obstype=7
  elseif ( icodetype == 210 .and. IGsensor == 4 ) then
         coverage_type="AMSUB"
         lcoverage_used=.true.
         coverage_obstype=7
  elseif ( icodetype == 210 .and. IGsensor == 15 ) then
         coverage_type="MHS"
         lcoverage_used=.true.
         coverage_obstype=7
  elseif ( icodetype == 210 .and. IGsensor == 40 ) then
         coverage_type="MWTS"
         lcoverage_used=.true.
         coverage_obstype=7
  elseif ( icodetype == 210 .and. IGsensor == 72 ) then
         coverage_type="MWTS2"
         lcoverage_used=.true.
         coverage_obstype=7
  elseif ( icodetype == 215 .and. IGsensor == 41 ) then
         coverage_type="MWHS"
         lcoverage_used=.true.
         coverage_obstype=7
 elseif ( icodetype == 215 .and. IGsensor == 73 ) then
         coverage_type="MWHS2"
         lcoverage_used=.true.
         coverage_obstype=7
 elseif ( icodetype == 215 .and. IGsensor == 17 ) then
         coverage_type="AMSRE"
         lcoverage_used=.true.
         coverage_obstype=7
 elseif ( icodetype == 215 .and. IGsensor == 71 ) then
         coverage_type="GMI"
         lcoverage_used=.true.
         coverage_obstype=7
 elseif ( icodetype == 215 .and. IGsensor == 9 ) then
         coverage_type="TMI"
         lcoverage_used=.true.
         coverage_obstype=7
 elseif ( icodetype == 215 .and. IGsensor == 34 ) then
         coverage_type="SAPHIR"
         lcoverage_used=.true.
         coverage_obstype=7
 elseif ( icodetype == 215 .and. IGsensor == 63 ) then
         coverage_type="AMSR2"
         lcoverage_used=.true.
         coverage_obstype=7
 elseif ( icodetype == 215 .and. IGsensor == 30 ) then
         coverage_type="WINDSAT"
         lcoverage_used=.true.
         coverage_obstype=7
 elseif ( icodetype == 215 .and. IGsensor == 10 ) then
         coverage_type="SSMIS"
         lcoverage_used=.true.
         coverage_obstype=7
 elseif ( icodetype == 215 .and. IGsensor == 6 ) then
         coverage_type="SSMI"
         lcoverage_used=.true.
         coverage_obstype=7
  elseif ( icodetype == 210 .and. (IGsensor == 20 .or. IGsensor == 21 .or. IGsensor == 22 &
          .or. IGsensor == 24 .or. IGsensor == 56) ) then
         coverage_type="GRAD"
         lcoverage_used=.true.
         coverage_obstype=7
  elseif ( any(Iobstype == (/1,2,4,5,6/) )) then
         coverage_type="CONV"
         lcoverage_used=.true.
         coverage_obstype=Iobstype
  endif
  if ( coverage_type == "AMV" ) then
    if ((int(rfbk(jd,idtyp)) == 3 .or. int(rfbk(jd,idtyp)) == 4) .and. rfbk(jd,ifgdp) /= rindef) then
          comp_method=mod(IGsensor,100)
          select case (comp_method)
            case (0,3,5)
              amv_comp_method="'ETHOD=WV'"
            case (1)
              amv_comp_method="'ETHOD=IR'"
            case (2)
              amv_comp_method="'ETHOD=VI'"
          end select
          WRITE(iunit_coverage, '(I8.8,X,I6.6,2(X,F7.2),X,I3,X,F9.1,X,A10,2(X,I3.3),3(X,F8.2),2(X,F5.1),4(X,I1))') &
            mfbk(jd,idate),mfbk(jd,irtim),rfbk(jd,irlat),rfbk(jd,irlon),IGsat,&
            rfbk(jd,idpre),amv_comp_method,IGsensor,int(rfbk(jd,idtyp)),rfbk(jd,idval),&
            rfbk(jd,ifgdp),rfbk(jd,iandp),rfbk(jd,iqi1),rfbk(jd,iqi3), iactive,ipassive,irejected,ibklisted
          if (.not.(.not.lundef .and. .not.lpassive .and. (lactive.and..not.lrejected))) lcoverage_used=.false.
          if (lcoverage_used) then
            WRITE(iunit_coverage_used, '(I8.8,X,I6.6,2(X,F7.2),X,I3,X,F9.1,X,A10,2(X,I3.3),3(X,F8.2),2(X,F5.1))') &
              mfbk(jd,idate),mfbk(jd,irtim),rfbk(jd,irlat),rfbk(jd,irlon),IGsat,&
              rfbk(jd,idpre),amv_comp_method,IGsensor,int(rfbk(jd,idtyp)),rfbk(jd,idval),&
              rfbk(jd,ifgdp),rfbk(jd,iandp),rfbk(jd,iqi1),rfbk(jd,iqi3)
          endif
     endif
  elseif (any(Iobstype == (/1,2,4,5,6/))) then
        WRITE(iunit_coverage, '(I8.8,X,I6.6,3(X,I3.3),X,2(X,F7.2),X,A1,A,A1)') &
          mfbk(jd,idate),mfbk(jd,irtim),coverage_obstype,icodetype,mfbk(jd,iobsubtyp),rfbk(jd,irlat),rfbk(jd,irlon),&
          "'",TRIM(chst),"'"
        qc_pge=rfbk(jd,ipbgr)
        if (qc_pge == rindef) qc_pge=9 !NULL is replace by 9 as was requested by Antonio
        if ( rfbk(jd,idval) /= rindef .and. rfbk(jd,ifgdp)/=rindef .and. rfbk(jd,iandp)/=rindef) then
          if (lcoverage_used) then
           if ( mfbk(jd,iobtyp) == 1 .and. icodetype == 140 ) then
             coverage_type="METAR"
             WRITE(iunit_coverage_used, '(A,X,I8.8,X,I6.6,3(X,I3.3),X,2(X,F7.2),X,A1,A,A1,X,5(X,F14.2),4(X,I1),X,F9.2,X,F5.3)') &
             coverage_type,mfbk(jd,idate),mfbk(jd,irtim),coverage_obstype,icodetype,mfbk(jd,iobsubtyp),rfbk(jd,irlat),&
             rfbk(jd,irlon),"'",TRIM(chst),"'",rfbk(jd,idtyp),&
             rfbk(jd,idval),rfbk(jd,ibcor),rfbk(jd,iandp),rfbk(jd,ifgdp),iactive,ipassive,irejected,ibklisted,rfbk(jd,idpre),&
             qc_pge
           elseif (mfbk(jd,iobtyp) == 1 .and. rfbk(jd,idpre) /= rindef ) then
             coverage_type="SYNOP"
             WRITE(iunit_coverage_used, &
               & '(A,X,I8.8,X,I6.6,3(X,I3.3),X,2(X,F7.2),X,A1,A,A1,X,5(X,F14.2),4(X,I1),X,F9.2,X,F9.2,X,F5.3)') &
             coverage_type,mfbk(jd,idate),mfbk(jd,irtim),coverage_obstype,icodetype,mfbk(jd,iobsubtyp),rfbk(jd,irlat),&
             rfbk(jd,irlon),"'",TRIM(chst),"'",rfbk(jd,idtyp),&
             rfbk(jd,idval),rfbk(jd,ibcor),rfbk(jd,iandp),rfbk(jd,ifgdp),iactive,ipassive,irejected,ibklisted,rfbk(jd,idpre),&
             qc_pge
           elseif (mfbk(jd,iobtyp) == 2 ) then
             coverage_type="AIRCRAFT"
             WRITE(iunit_coverage_used, '(A,X,I8.8,X,I6.6,3(X,I3.3),X,2(X,F7.2),X,A1,A,A1,X,5(X,F14.2),4(X,I1),X,F9.2,X,F5.3)') &
             coverage_type,mfbk(jd,idate),mfbk(jd,irtim),coverage_obstype,icodetype,mfbk(jd,iobsubtyp),rfbk(jd,irlat),&
             rfbk(jd,irlon),"'",TRIM(chst),"'",rfbk(jd,idtyp),&
             rfbk(jd,idval),rfbk(jd,ibcor),rfbk(jd,iandp),rfbk(jd,ifgdp),iactive,ipassive,irejected,ibklisted,rfbk(jd,idpre),&
             qc_pge
           elseif (mfbk(jd,iobtyp) == 4 ) then
             coverage_type="DRIBU"
             WRITE(iunit_coverage_used, '(A,X,I8.8,X,I6.6,3(X,I3.3),X,2(X,F7.2),X,A1,A,A1,X,5(X,F14.2),4(X,I1),X,F9.2,X,F5.3)') &
             coverage_type,mfbk(jd,idate),mfbk(jd,irtim),coverage_obstype,icodetype,mfbk(jd,iobsubtyp),rfbk(jd,irlat),&
             rfbk(jd,irlon),"'",TRIM(chst),"'",rfbk(jd,idtyp),&
             rfbk(jd,idval),rfbk(jd,ibcor),rfbk(jd,iandp),rfbk(jd,ifgdp),iactive,ipassive,irejected,ibklisted,rfbk(jd,idpre),&
             qc_pge
           elseif (mfbk(jd,iobtyp) == 5 ) then
             coverage_type="RS"
             WRITE(iunit_coverage_used, &
               & '(A,X,I8.8,X,I6.6,3(X,I3.3),X,2(X,F7.2),X,A1,A,A1,X,F9.2,X,5(X,F14.2),4(X,I1),X,I3.3,X,F5.3)') &
             coverage_type,mfbk(jd,idate),mfbk(jd,irtim),coverage_obstype,icodetype,mfbk(jd,iobsubtyp),rfbk(jd,irlat),&
             rfbk(jd,irlon),"'",TRIM(chst),"'",rfbk(jd,idpre),rfbk(jd,idtyp),&
             rfbk(jd,idval),rfbk(jd,ibcor),rfbk(jd,iandp),rfbk(jd,ifgdp),iactive,ipassive,irejected,ibklisted, isonde_type,&
             qc_pge
           elseif (mfbk(jd,iobtyp) == 6) then
             coverage_type="PILOT"
             WRITE(iunit_coverage_used, &
               & '(A,X,I8.8,X,I6.6,3(X,I3.3),X,2(X,F7.2),X,A1,A,A1,X,F9.2,X,5(X,F14.2),4(X,I1),X,I3.3,X,F5.3)') &
             coverage_type,mfbk(jd,idate),mfbk(jd,irtim),coverage_obstype,icodetype,mfbk(jd,iobsubtyp),rfbk(jd,irlat),&
             rfbk(jd,irlon),"'",TRIM(chst),"'",rfbk(jd,idpre),rfbk(jd,idtyp),&
             rfbk(jd,idval),rfbk(jd,ibcor),rfbk(jd,iandp),rfbk(jd,ifgdp),iactive,ipassive,irejected,ibklisted, isonde_type,&
             qc_pge
           endif
          endif
        endif
  elseif ( coverage_type == "SCATT" ) then
        WRITE(iunit_coverage, '(I8.8,X,I6.6,2(X,I3.3),X,2(X,F7.2),X,I3)') &
          mfbk(jd,idate),mfbk(jd,irtim),coverage_obstype,icodetype,rfbk(jd,irlat),rfbk(jd,irlon),IGsat
        if (.not.(.not.lundef .and. .not.lpassive .and. (lactive.and..not.lrejected))) lcoverage_used=.false.
        if (lcoverage_used) then
            WRITE(iunit_coverage_used, '(I8.8,X,I6.6,2(X,F7.2),X,I3,X,I3.3,3(X,F8.2))') &
              mfbk(jd,idate),mfbk(jd,irtim),rfbk(jd,irlat),rfbk(jd,irlon),IGsat,&
              int(rfbk(jd,idtyp)),rfbk(jd,idval),&
              rfbk(jd,ifgdp),rfbk(jd,iandp)
        endif
  elseif ( coverage_type == "AIRS" .or. coverage_type == "IASI" .or. coverage_type == "CrIS" ) then
        if ( int(rfbk(jd,idpre)) == 1 .or. int(rfbk(jd,idpre)) == 16 ) then  ! print results only for one channel
         WRITE(iunit_coverage, '(I8.8,X,I6.6,2(X,I3.3),X,2(X,F7.2),X,I3)') &
          mfbk(jd,idate),mfbk(jd,irtim),coverage_obstype,icodetype,rfbk(jd,irlat),rfbk(jd,irlon),IGsat
        endif
        if (.not.(.not.lundef .and. .not.lpassive .and. (lactive.and..not.lrejected))) lcoverage_used=.false.
        if (lcoverage_used) then
          WRITE(iunit_coverage_used, '(I8.8,X,I6.6,2(X,F7.2),X,I3,X,I4,3(X,F10.2))') &
           mfbk(jd,idate),mfbk(jd,irtim),rfbk(jd,irlat),rfbk(jd,irlon),IGsat,int(rfbk(jd,idpre)),&
           rfbk(jd,idval),rfbk(jd,ifgdp),rfbk(jd,iandp)
        endif
  else
        WRITE(iunit_coverage, '(I8.8,X,I6.6,2(X,I3.3),X,2(X,F7.2),X,I3)') &
          mfbk(jd,idate),mfbk(jd,irtim),coverage_obstype,icodetype,rfbk(jd,irlat),rfbk(jd,irlon),IGsat
        if (.not.(.not.lundef .and. .not.lpassive .and. (lactive.and..not.lrejected))) lcoverage_used=.false.
        if (lcoverage_used) then
          WRITE(iunit_coverage_used, '(I8.8,X,I6.6,2(X,F7.2),X,I3,X,I4,3(X,F10.2))') &
           mfbk(jd,idate),mfbk(jd,irtim),rfbk(jd,irlat),rfbk(jd,irlon),IGsat,int(rfbk(jd,idpre)),&
           rfbk(jd,idval),rfbk(jd,ifgdp),rfbk(jd,iandp)
        endif
  endif
end

