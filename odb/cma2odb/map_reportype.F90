subroutine map_reportype(groupid, satid, bufrtype,subtype,obstype,&
  & codetype,sensor,reportype,satinst, product_type, accumulation_length)
use parkind1, only : JPIM, JPRB
implicit none
integer(kind=JPIM),intent(out)   :: groupid
integer(kind=JPIM), intent(in)   :: sensor, satid
integer(kind=JPIM), intent(in)   :: bufrtype, subtype, obstype, codetype
integer(kind=JPIM), intent(out)  :: reportype, satinst
integer(kind=JPIM), intent(in), OPTIONAL  :: product_type
integer(kind=JPIM), intent(in), OPTIONAL  :: accumulation_length
if ((sensor == 0) .and. (satid == 708) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 1
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 706) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 2
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 707) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 3
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 200) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 4
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 201) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 5
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 202) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 6
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 203) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 7
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 204) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 8
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 205) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 9
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 206) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 10
  satinst = 606
end if
if ((sensor == 0) .and. (satid == 207) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 11
  satinst = 606
end if
if ((sensor == 0) .and. (satid == 208) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 12
  satinst = 606
end if
if ((sensor == 0) .and. (satid == 209) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 13
  satinst = 607
end if
if ((sensor == 0) .and. (satid == 223) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 14
  satinst = 607
end if
if ((sensor == 0) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 15
  satinst = 607
end if
if ((sensor == 0) .and. (satid == 200) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 16
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 201) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 17
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 202) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 18
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 203) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 19
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 706) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 20
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 707) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 21
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 708) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 22
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 204) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 23
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 205) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 24
  satinst = 605
end if
if ((sensor == 0) .and. (satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 1
  reportype = 25
  satinst = 607
end if
if ((sensor == 3) .and. (satid == 206) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1001
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 207) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1002
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 208) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1003
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 209) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1004
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 223) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1005
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1007
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 784) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1008
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 2
  reportype = 1009
  satinst = 570
end if
if ((sensor == 4) .and. (satid == 206) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 3
  reportype = 2001
  satinst = 574
end if
if ((sensor == 4) .and. (satid == 207) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 3
  reportype = 2002
  satinst = 574
end if
if ((sensor == 4) .and. (satid == 208) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 3
  reportype = 2003
  satinst = 574
end if
if ((sensor == 4) .and. (satid == 209) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 3
  reportype = 2004
  satinst = 574
end if
if ((sensor == 4) .and. (satid == 206) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 44
  reportype = 43001
  satinst = 574
end if
if ((sensor == 4) .and. (satid == 207) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 44
  reportype = 43002
  satinst = 574
end if
if ((sensor == 4) .and. (satid == 208) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 44
  reportype = 43003
  satinst = 574
end if
if ((sensor == 4) .and. (satid == 209) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 44
  reportype = 43004
  satinst = 574
end if
if ((sensor == 15) .and. (satid == 223) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 4
  reportype = 3001
  satinst = 203
end if
if ((sensor == 15) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 4
  reportype = 3002
  satinst = 203
end if
if ((sensor == 15) .and. (satid == 209) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 4
  reportype = 3003
  satinst = 203
end if
if ((sensor == 15) .and. (satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 4
  reportype = 3004
  satinst = 203
end if
if ((sensor == 15) .and. (satid == 223) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 45
  reportype = 44001
  satinst = 203
end if
if ((sensor == 15) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 45
  reportype = 44002
  satinst = 203
end if
if ((sensor == 15) .and. (satid == 209) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 45
  reportype = 44003
  satinst = 203
end if
if ((sensor == 15) .and. (satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 45
  reportype = 44004
  satinst = 203
end if
if ((sensor == 22) .and. (satid == 252) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4002
  satinst = 615
end if
if ((sensor == 22) .and. (satid == 253) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4003
  satinst = 615
end if
if ((sensor == 22) .and. (satid == 254) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4004
  satinst = 615
end if
if ((sensor == 22) .and. (satid == 255) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4005
  satinst = 615
end if
if ((sensor == 22) .and. (satid == 256) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4006
  satinst = 615
end if
if ((sensor == 20) .and. (satid == 54) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4007
  satinst = 205
end if
if ((sensor == 21) .and. (satid == 55) .and. &
(bufrtype == 5) .and. (subtype == 189) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4008
  satinst = 207
end if
if ((sensor == 21) .and. (satid == 56) .and. &
(bufrtype == 5) .and. (subtype == 189) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4009
  satinst = 207
end if
if ((sensor == 24) .and. (satid == 171) .and. &
(bufrtype == 5) .and. (subtype == 189) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4010
  satinst = 294
end if
if ((sensor == 22) .and. (satid == 257) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4011
  satinst = 615
end if
if ((sensor == 24) .and. (satid == 172) .and. &
(bufrtype == 5) .and. (subtype == 189) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4012
  satinst = 294
end if
if ((sensor == 21) .and. (satid == 56) .and. &
(bufrtype == 5) .and. (subtype == 190) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4013
  satinst = 207
end if
if ((sensor == 22) .and. (satid == 258) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4014
  satinst = 615
end if
if ((sensor == 22) .and. (satid == 259) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4015
  satinst = 615
end if
if ((sensor == 21) .and. (satid == 57) .and. &
(bufrtype == 5) .and. (subtype == 190) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4016
  satinst = 207
end if
if ((sensor == 20) .and. (satid == 52) .and. &
(bufrtype == 5) .and. (subtype == 89) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 5
  reportype = 4017
  satinst = 205
end if
if ((sensor == 170) .and. (satid == 2) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5001
  satinst = 170
end if
if ((sensor == 207) .and. (satid == 55) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5002
  satinst = 207
end if
if ((sensor == 207) .and. (satid == 56) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5003
  satinst = 207
end if
if ((sensor == 387) .and. (satid == 785) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5004
  satinst = 387
end if
if ((sensor == 394) .and. (satid == 785) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5005
  satinst = 394
end if
if ((sensor == 624) .and. (satid == 201) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5006
  satinst = 624
end if
if ((sensor == 624) .and. (satid == 203) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5007
  satinst = 624
end if
if ((sensor == 624) .and. (satid == 205) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5008
  satinst = 624
end if
if ((sensor == 624) .and. (satid == 207) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5009
  satinst = 624
end if
if ((sensor == 624) .and. (satid == 208) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5010
  satinst = 624
end if
if ((sensor == 624) .and. (satid == 209) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5011
  satinst = 624
end if
if ((sensor == 624) .and. (satid == 223) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5012
  satinst = 624
end if
if ((sensor == 220) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5013
  satinst = 220
end if
if ((sensor == 175) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5014
  satinst = 175
end if
if ((sensor == 172) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5015
  satinst = 172
end if
if ((sensor == 161) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5016
  satinst = 161
end if
if ((sensor == 431) .and. (satid == 321) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5017
  satinst = 431
end if
if ((sensor == 624) .and. (satid == 767) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5018
  satinst = 624
end if
if ((sensor == 389) .and. (satid == 784) .and. &
(bufrtype == 3) .and. (subtype == 207) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5019
  satinst = 389
end if
if ((sensor == 389) .and. (satid == 783) .and. &
(bufrtype == 3) .and. (subtype == 207) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5020
  satinst = 389
end if
if ((sensor == 516) .and. (satid == 140) .and. &
(bufrtype == 3) .and. (subtype == 215) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5021
  satinst = 516
end if
if ((sensor == 431) .and. (satid == 767) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5022
  satinst = 431
end if
if ((sensor == 431) .and. (satid == 782) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5023
  satinst = 431
end if
if ((sensor == 221) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 208) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5024
  satinst = 221
end if
if ((sensor == 170) .and. (satid == 2) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5025
  satinst = 170
end if
if ((sensor == 207) .and. (satid == 55) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5026
  satinst = 207
end if
if ((sensor == 207) .and. (satid == 56) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5027
  satinst = 207
end if
if ((sensor == 387) .and. (satid == 785) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5028
  satinst = 387
end if
if ((sensor == 394) .and. (satid == 785) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5029
  satinst = 394
end if
if ((sensor == 624) .and. (satid == 201) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5030
  satinst = 624
end if
if ((sensor == 624) .and. (satid == 203) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5031
  satinst = 624
end if
if ((sensor == 624) .and. (satid == 205) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5032
  satinst = 624
end if
if ((sensor == 624) .and. (satid == 207) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5033
  satinst = 624
end if
if ((sensor == 624) .and. (satid == 208) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5034
  satinst = 624
end if
if ((sensor == 624) .and. (satid == 209) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5035
  satinst = 624
end if
if ((sensor == 624) .and. (satid == 223) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5036
  satinst = 624
end if
if ((sensor == 220) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5037
  satinst = 220
end if
if ((sensor == 175) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5038
  satinst = 175
end if
if ((sensor == 172) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5039
  satinst = 172
end if
if ((sensor == 161) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5040
  satinst = 161
end if
if ((sensor == 431) .and. (satid == 321) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5041
  satinst = 431
end if
if ((sensor == 624) .and. (satid == 767) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5042
  satinst = 624
end if
if ((sensor == 431) .and. (satid == 767) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5043
  satinst = 431
end if
if ((sensor == 431) .and. (satid == 782) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5044
  satinst = 431
end if
if ((sensor == 175) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 215) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5045
  satinst = 175
end if
if ((sensor == 175) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 208) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5046
  satinst = 175
end if
if ((sensor == 220) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 208) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5047
  satinst = 220
end if
if ((sensor == 394) .and. (satid == 785) .and. &
(bufrtype == 3) .and. (subtype == 208) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5048
  satinst = 394
end if
if ((sensor == 90) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 208) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5049
  satinst = 90
end if
if ((sensor == 170) .and. (satid == 2) .and. &
(bufrtype == 3) .and. (subtype == 208) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5050
  satinst = 170
end if
if ((sensor == 220) .and. (satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5057
  satinst = 220
end if
if ((sensor == 207) .and. (satid == 57) .and. &
(bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5058
  satinst = 207
end if
if ((sensor == 220) .and. (satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 208) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5061
  satinst = 220
end if
if ((sensor == 220) .and. (satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 205) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 6
  reportype = 5062
  satinst = 220
end if
if ((sensor == 174) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 212) .and. (obstype == 7) .and. (codetype == 214)) then 
  groupid = 7
  reportype = 6001
  satinst = 174
end if
if ((satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7001
end if
if ((satid == 41) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7002
end if
if ((satid == 722) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7003
end if
if ((satid == 740) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7004
end if
if ((satid == 741) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7005
end if
if ((satid == 742) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7006
end if
if ((satid == 743) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7007
end if
if ((satid == 744) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7008
end if
if ((satid == 745) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7009
end if
if ((satid == 42) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7010
end if
if ((satid == 786) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7011
end if
if ((satid == 820) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7012
end if
if ((satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7013
end if

! add Grace-B

if ((satid == 723) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7014
end if

! add Tandem-X

if ((satid == 43) .and. &
(bufrtype == 3) .and. (subtype == 250) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid = 8
  reportype = 7015
end if


if ((sensor == 150) .and. (satid == 1) .and. &
(bufrtype == 12) .and. (subtype == 8) .and. (obstype == 9) .and. (codetype == 8)) then 
  groupid = 10
  reportype = 9001
  satinst = 150
end if
if ((sensor == 150) .and. (satid == 1) .and. &
(bufrtype == 12) .and. (subtype == 122) .and. (obstype == 9) .and. (codetype == 122)) then 
  groupid = 10
  reportype = 9002
  satinst = 150
end if
if ((sensor == 150) .and. (satid == 2) .and. &
(bufrtype == 12) .and. (subtype == 122) .and. (obstype == 9) .and. (codetype == 122)) then 
  groupid = 10
  reportype = 9003
  satinst = 150
end if
if ((sensor == 313) .and. (satid == 281) .and. &
(bufrtype == 12) .and. (subtype == 137) .and. (obstype == 9) .and. (codetype == 301)) then 
  groupid = 10
  reportype = 9004
  satinst = 313
end if
if ((sensor == 190) .and. (satid == 4) .and. &
(bufrtype == 12) .and. (subtype == 139) .and. (obstype == 9) .and. (codetype == 139)) then 
  groupid = 10
  reportype = 9005
  satinst = 190
end if
if ((sensor == 288) .and. (satid == 421) .and. &
(bufrtype == 12) .and. (subtype == 135) .and. (obstype == 9) .and. (codetype == 302)) then 
  groupid = 10
  reportype = 9006
  satinst = 288
end if
if ((sensor == 190) .and. (satid == 3) .and. &
(bufrtype == 12) .and. (subtype == 139) .and. (obstype == 9) .and. (codetype == 139)) then 
  groupid = 10
  reportype = 9007
  satinst = 190
end if
if ((sensor == 6) .and. (satid == 240) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10001
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 241) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10002
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 242) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10003
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 243) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10004
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 244) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10005
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 246) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10006
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 247) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10007
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 248) .and. &
(bufrtype == 12) .and. (subtype == 127) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 11
  reportype = 10008
  satinst = 905
end if
if ((sensor == 16) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 240) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 12
  reportype = 11001
  satinst = 221
end if
if ((sensor == 16) .and. (satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 240) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 12
  reportype = 11002
  satinst = 221
end if
if ((sensor == 11) .and. (satid == 784) .and. &
(bufrtype == 3) .and. (subtype == 57) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 13
  reportype = 12001
  satinst = 420
end if
if ((sensor == 10) .and. (satid == 249) .and. &
(bufrtype == 3) .and. (subtype == 49) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 14
  reportype = 13001
  satinst = 908
end if
if ((sensor == 10) .and. (satid == 285) .and. &
(bufrtype == 3) .and. (subtype == 49) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 14
  reportype = 13002
  satinst = 908
end if
if ((sensor == 10) .and. (satid == 286) .and. &
(bufrtype == 3) .and. (subtype == 49) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 14
  reportype = 13003
  satinst = 908
end if
if ((sensor == 9) .and. (satid == 282) .and. &
(bufrtype == 3) .and. (subtype == 129) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 15
  reportype = 14001
  satinst = 365
end if
if ((sensor == 17) .and. (satid == 784) .and. &
(bufrtype == 3) .and. (subtype == 59) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 16
  reportype = 15001
  satinst = 479
end if
if ((sensor == 63) .and. (satid == 122) .and. &
(bufrtype == 3) .and. (subtype == 60) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 42
  reportype = 41001
  satinst = 478
end if
if ((sensor == 18) .and. (satid == 46) .and. &
(bufrtype == 30) .and. (subtype == 203) .and. (obstype == 7) .and. (codetype == 400)) then 
  groupid = 19
  reportype = 18001
  satinst = 176
end if
if ((sensor == 30) .and. (satid == 283) .and. &
(bufrtype == 3) .and. (subtype == 156) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 20
  reportype = 19001
  satinst = 953
end if
if ((sensor == 6) .and. (satid == 241) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 21
  reportype = 20001
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 242) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 21
  reportype = 20002
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 243) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 21
  reportype = 20003
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 244) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 21
  reportype = 20004
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 246) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 21
  reportype = 20005
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 247) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 21
  reportype = 20006
  satinst = 905
end if
if ((sensor == 6) .and. (satid == 248) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 21
  reportype = 20007
  satinst = 905
end if
if ((sensor == 3) .and. (satid == 206) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 22
  reportype = 21001
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 207) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 22
  reportype = 21002
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 208) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 22
  reportype = 21003
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 209) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 22
  reportype = 21004
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 223) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 22
  reportype = 21005
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 22
  reportype = 21007
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 784) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 22
  reportype = 21008
  satinst = 570
end if
if ((sensor == 3) .and. (satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 22
  reportype = 21009
  satinst = 570
end if
if ((sensor == 17) .and. (satid == 784) .and. &
(bufrtype == 3) .and. (subtype == 59) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 23
  reportype = 22001
  satinst = 479
end if
if ((sensor == 9) .and. (satid == 282) .and. &
(bufrtype == 3) .and. (subtype == 129) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 24
  reportype = 23001
  satinst = 365
end if
if ((sensor == 10) .and. (satid == 249) .and. &
(bufrtype == 3) .and. (subtype == 49) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 25
  reportype = 24001
  satinst = 908
end if
if ((sensor == 41) .and. (satid == 520) .and. &
(bufrtype == 3) .and. (subtype == 154) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 27
  reportype = 26001
  satinst = 936
end if
if ((sensor == 41) .and. (satid == 521) .and. &
(bufrtype == 3) .and. (subtype == 154) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 27
  reportype = 26002
  satinst = 936
end if
if ((sensor == 40) .and. (satid == 520) .and. &
(bufrtype == 3) .and. (subtype == 154) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 28
  reportype = 27001
  satinst = 934
end if
if ((sensor == 40) .and. (satid == 521) .and. &
(bufrtype == 3) .and. (subtype == 154) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 28
  reportype = 27002
  satinst = 934
end if
if ((sensor == 43) .and. (satid == 520) .and. &
(bufrtype == 3) .and. (subtype == 153) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 29
  reportype = 28001
  satinst = 938
end if
if ((sensor == 43) .and. (satid == 521) .and. &
(bufrtype == 3) .and. (subtype == 153) .and. (obstype == 16) .and. (codetype == 215)) then 
  groupid = 29
  reportype = 28002
  satinst = 938
end if
if ((sensor == 42) .and. (satid == 520) .and. &
(bufrtype == 3) .and. (subtype == 154) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 30
  reportype = 29001
  satinst = 933
end if
if ((sensor == 42) .and. (satid == 521) .and. &
(bufrtype == 3) .and. (subtype == 154) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 30
  reportype = 29002
  satinst = 933
end if
if ((sensor == 1) .and. (satid == 708) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30001
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 706) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30002
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 707) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30003
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 200) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30004
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 201) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30005
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 202) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30006
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 203) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30007
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 204) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30008
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 205) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30009
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 200) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30010
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 202) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30011
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 203) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30012
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 706) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30013
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 707) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30014
  satinst = 623
end if
if ((sensor == 1) .and. (satid == 708) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 31
  reportype = 30015
  satinst = 623
end if
if ((sensor == 2) .and. (satid == 708) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31001
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 706) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31002
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 707) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31003
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 200) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31004
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 201) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31005
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 203) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31006
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 204) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31007
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 205) .and. &
(bufrtype == 3) .and. (subtype == 55) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31008
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 200) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31009
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 201) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31010
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 203) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31011
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 706) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31012
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 707) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31013
  satinst = 627
end if
if ((sensor == 2) .and. (satid == 708) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 32
  reportype = 31014
  satinst = 627
end if
if ((sensor == 7) .and. (satid == 702) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 33
  reportype = 32001
  satinst = 990
end if
if ((sensor == 7) .and. (satid == 703) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 33
  reportype = 32002
  satinst = 990
end if
if ((sensor == 7) .and. (satid == 704) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 33
  reportype = 32003
  satinst = 990
end if
if ((sensor == 7) .and. (satid == 705) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 33
  reportype = 32004
  satinst = 990
end if
if ((sensor == 8) .and. (satid == 702) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 34
  reportype = 33001
  satinst = 991
end if
if ((sensor == 8) .and. (satid == 703) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 34
  reportype = 33002
  satinst = 991
end if
if ((sensor == 8) .and. (satid == 704) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 34
  reportype = 33003
  satinst = 991
end if
if ((sensor == 8) .and. (satid == 705) .and. &
(bufrtype == 3) .and. (subtype == 54) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 34
  reportype = 33004
  satinst = 991
end if
if ((sensor == 19) .and. (satid == 224) .and. &
(bufrtype == 21) .and. (subtype == 201) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 35
  reportype = 34001
  satinst = 621
end if
if ((sensor == 19) .and. (satid == 224) .and. &
(bufrtype == 21) .and. (subtype == 201) .and. (obstype == 16) .and. (codetype == 215)) then
  groupid = 50
  reportype = 49001
  satinst = 621
end if
if ((sensor == 90) .and. (satid == 783) .and. &
(bufrtype == 3) .and. (subtype == 229) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35001
  satinst = 90
end if
if ((sensor == 170) .and. (satid == 2) .and. &
(bufrtype == 3) .and. (subtype == 209) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35002
  satinst = 170
end if
if ((sensor == 175) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 209) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35003
  satinst = 175
end if
if ((sensor == 220) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 209) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35004
  satinst = 220
end if
if ((sensor == 221) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 228) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35005
  satinst = 221
end if
if ((sensor == 175) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 228) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35006
  satinst = 175
end if
if ((sensor == 221) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 229) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35007
  satinst = 221
end if
if ((sensor == 394) .and. (satid == 785) .and. &
(bufrtype == 3) .and. (subtype == 209) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35008
  satinst = 394
end if
if ((sensor == 516) .and. (satid == 140) .and. &
(bufrtype == 3) .and. (subtype == 228) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35009
  satinst = 516
end if
if ((sensor == 220) .and. (satid == 4) .and. &
(bufrtype == 3) .and. (subtype == 229) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35010
  satinst = 220
end if
if ((sensor == 221) .and. (satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 229) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35011
  satinst = 221
end if
if ((sensor == 220) .and. (satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 209) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35012
  satinst = 220
end if
if ((sensor == 220) .and. (satid == 3) .and. &
(bufrtype == 3) .and. (subtype == 229) .and. (obstype == 7) .and. (codetype == 206)) then 
  groupid = 36
  reportype = 35013
  satinst = 220
end if
if ((sensor == 27) .and. (satid == 224) .and. &
(bufrtype == 21) .and. (subtype == 202) .and. (obstype == 7) .and. (codetype == 210)) then 
  groupid = 37
  reportype = 36001
  satinst = 620
end if
if ((sensor == 72) .and. (satid == 522) .and. &
(bufrtype == 3) .and. (subtype == 154) .and. (obstype == 7) .and. (codetype == 210)) then
  groupid = 56
  reportype = 55001
  satinst = 954
end if
if ((sensor == 73) .and. (satid == 522) .and. &
(bufrtype == 3) .and. (subtype == 154) .and. (obstype == 16) .and. (codetype == 215)) then
  groupid = 58 
  reportype = 57001
  satinst = 953
end if
if ((sensor == 42) .and. (satid == 522) .and. &
(bufrtype == 3) .and. (subtype == 154) .and. (obstype == 7) .and. (codetype == 210)) then
  groupid = 30
  reportype = 29003
  satinst = 933
end if
if ((sensor == 43) .and. (satid == 522) .and. &
(bufrtype == 3) .and. (subtype == 153) .and. (obstype == 16) .and. (codetype == 215)) then
  groupid = 29
  reportype = 28003
  satinst = 938
end if
if ((satid == 59) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8001
end if
if ((satid == 50) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8002
end if
if ((satid == 51) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8003
end if
if ((satid == 52) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8004
end if
if ((satid == 53) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8005
end if
if ((satid == 54) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8006
end if
if ((satid == 55) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8007
end if
if ((satid == 56) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8008
end if
if ((satid == 152) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8009
end if
if ((satid == 171) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8010
end if
if ((satid == 253) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8011
end if
if ((satid == 254) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8012
end if
if ((satid == 255) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8013
end if
if ((satid == 256) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8014
end if
if ((satid == 206) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8015
end if
if ((satid == 207) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8016
end if
if ((satid == 208) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8017
end if
if ((satid == 209) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8018
end if
if ((satid == 223) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8019
end if
if ((satid == 783) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8020
end if
if ((satid == 784) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8021
end if
if ((satid == 513) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8022
end if
if ((satid == 514) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8023
end if
if ((satid == 515) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8024
end if
if ((satid == 257) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8025
end if
if ((satid == 172) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8026
end if
if ((satid == 4) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8027
end if
if ((satid == 258) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8028
end if
if ((satid == 259) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8029
end if
if ((satid == 3) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8030
end if
if ((satid == 57) .and. &
(bufrtype == 5) .and. (subtype == 87) .and. (obstype == 3) .and. (codetype == 90)) then 
  groupid = 9
  reportype = 8031
end if
if ((satid == 60) .and. &
(bufrtype == 12) .and. (subtype == 213) .and. (obstype == 12) .and. (codetype == 123)) then 
  groupid = 38
  reportype = 37001
end if
if ((satid == 260) .and. &
(bufrtype == 12) .and. (subtype == 214) .and. (obstype == 12) .and. (codetype == 123)) then 
  groupid = 38
  reportype = 37002
end if
if ((satid == 261) .and. &
(bufrtype == 12) .and. (subtype == 216) .and. (obstype == 12) .and. (codetype == 123)) then 
  groupid = 38
  reportype = 37003
end if
if ((satid == 1) .and. &
(bufrtype == 12) .and. (subtype == 123) .and. (obstype == 12) .and. (codetype == 123)) then 
  groupid = 38
  reportype = 37004
end if
if ((satid == 2) .and. &
(bufrtype == 12) .and. (subtype == 123) .and. (obstype == 12) .and. (codetype == 123)) then 
  groupid = 38
  reportype = 37005
end if
if ((satid == 47) .and. &
(bufrtype == 12) .and. (subtype == 217) .and. (obstype == 12) .and. (codetype == 123)) then 
  groupid = 38
  reportype = 37006
end if
if ((satid == 441) .and. &
(bufrtype == 12) .and. (subtype == 218) .and. (obstype == 12) .and. (codetype == 123)) then 
  groupid = 38
  reportype = 37007
end if
if ((bufrtype == 0) .and. (subtype == 3) .and. (obstype == 1) .and. (codetype == 14)) then 
  groupid = 17
  reportype = 16001
end if
if ((bufrtype == 0) .and. (subtype == 1) .and. (obstype == 1) .and. (codetype == 11)) then 
  groupid = 17
  reportype = 16002
end if
if ((bufrtype == 0) .and. (subtype == 9) .and. (obstype == 1) .and. (codetype == 11)) then 
  groupid = 17
  reportype = 16003
end if
if ((bufrtype == 0) .and. (subtype == 140) .and. (obstype == 1) .and. (codetype == 140)) then 
  groupid = 17
  reportype = 16004
end if
if ((bufrtype == 1) .and. (subtype == 21) .and. (obstype == 4) .and. (codetype == 165)) then 
  groupid = 17
  reportype = 16005
end if
if ((bufrtype == 1) .and. (subtype == 13) .and. (obstype == 1) .and. (codetype == 24)) then 
  groupid = 17
  reportype = 16006
end if
if ((bufrtype == 1) .and. (subtype == 19) .and. (obstype == 1) .and. (codetype == 23)) then 
  groupid = 17
  reportype = 16007
end if
if ((bufrtype == 1) .and. (subtype == 11) .and. (obstype == 1) .and. (codetype == 21)) then 
  groupid = 17
  reportype = 16008
end if
if ((bufrtype == 1) .and. (subtype == 9) .and. (obstype == 1) .and. (codetype == 21)) then 
  groupid = 17
  reportype = 16009
end if
if ((bufrtype == 1) .and. (subtype == 22) .and. (obstype == 4) .and. (codetype == 63)) then 
  groupid = 17
  reportype = 16010
end if
if ((bufrtype == 1) .and. (subtype == 23) .and. (obstype == 4) .and. (codetype == 64)) then 
  groupid = 17
  reportype = 16011
end if
if ((bufrtype == 1) .and. (subtype == 110) .and. (obstype == 1) .and. (codetype == 110)) then 
  groupid = 17
  reportype = 16012
end if
if ((bufrtype == 2) .and. (subtype == 91) .and. (obstype == 6) .and. (codetype == 32)) then 
  groupid = 17
  reportype = 16013
end if
if ((bufrtype == 2) .and. (subtype == 92) .and. (obstype == 6) .and. (codetype == 33)) then 
  groupid = 17
  reportype = 16014
end if
if ((bufrtype == 2) .and. (subtype == 95) .and. (obstype == 6) .and. (codetype == 34)) then 
  groupid = 17
  reportype = 16015
end if
if ((bufrtype == 2) .and. (subtype == 96) .and. (obstype == 6) .and. (codetype == 34)) then 
  groupid = 17
  reportype = 16016
end if
if ((bufrtype == 2) .and. (subtype == 96) .and. (obstype == 6) .and. (codetype == 134)) then 
  groupid = 17
  reportype = 16017
end if
if ((bufrtype == 2) .and. (subtype == 96) .and. (obstype == 6) .and. (codetype == 131)) then 
  groupid = 17
  reportype = 16018
end if
if ((bufrtype == 2) .and. (subtype == 102) .and. (obstype == 5) .and. (codetype == 36)) then 
  groupid = 17
  reportype = 16019
end if
if ((bufrtype == 2) .and. (subtype == 103) .and. (obstype == 5) .and. (codetype == 135)) then 
  groupid = 17
  reportype = 16020
end if
if ((bufrtype == 2) .and. (subtype == 106) .and. (obstype == 5) .and. (codetype == 37)) then 
  groupid = 17
  reportype = 16021
end if
if ((bufrtype == 2) .and. (subtype == 101) .and. (obstype == 5) .and. (codetype == 35)) then 
  groupid = 17
  reportype = 16022
end if
if ((bufrtype == 2) .and. (subtype == 104) .and. (obstype == 5) .and. (codetype == 39)) then 
  groupid = 17
  reportype = 16023
end if
if ((bufrtype == 2) .and. (subtype == 105) .and. (obstype == 5) .and. (codetype == 40)) then 
  groupid = 17
  reportype = 16024
end if
if ((bufrtype == 0) .and. (subtype == 28) .and. (obstype == 1) .and. (codetype == 17)) then 
  groupid = 17
  reportype = 16025
end if
if ((bufrtype == 4) .and. (subtype == 142) .and. (obstype == 2) .and. (codetype == 141)) then 
  groupid = 17
  reportype = 16026
end if
if ((bufrtype == 4) .and. (subtype == 141) .and. (obstype == 2) .and. (codetype == 41)) then 
  groupid = 17
  reportype = 16027
end if
if ((bufrtype == 4) .and. (subtype == 143) .and. (obstype == 2) .and. (codetype == 241)) then 
  groupid = 17
  reportype = 16028
end if
if ((bufrtype == 4) .and. (subtype == 144) .and. (obstype == 2) .and. (codetype == 144)) then 
  groupid = 17
  reportype = 16029
end if
if ((bufrtype == 4) .and. (subtype == 145) .and. (obstype == 2) .and. (codetype == 145)) then 
  groupid = 17
  reportype = 16030
end if
if ((bufrtype == 253) .and. (subtype == 164) .and. (obstype == 8) .and. (codetype == 180)) then 
  groupid = 17
  reportype = 16031
end if
if ((bufrtype == 3) .and. (subtype == 161) .and. (obstype == 8) .and. (codetype == 180)) then 
  groupid = 17
  reportype = 16032
end if
if ((bufrtype == 3) .and. (subtype == 61) .and. (obstype == 7) .and. (codetype == 86)) then 
  groupid = 17
  reportype = 16037
end if
if ((bufrtype == 3) .and. (subtype == 62) .and. (obstype == 7) .and. (codetype == 86)) then 
  groupid = 17
  reportype = 16038
end if
if ((bufrtype == 3) .and. (subtype == 63) .and. (obstype == 7) .and. (codetype == 86)) then 
  groupid = 17
  reportype = 16039
end if
if ((bufrtype == 3) .and. (subtype == 65) .and. (obstype == 7) .and. (codetype == 86)) then 
  groupid = 17
  reportype = 16040
end if
if ((bufrtype == 3) .and. (subtype == 71) .and. (obstype == 7) .and. (codetype == 186)) then 
  groupid = 17
  reportype = 16041
end if
if ((bufrtype == 3) .and. (subtype == 72) .and. (obstype == 7) .and. (codetype == 186)) then 
  groupid = 17
  reportype = 16042
end if
if ((bufrtype == 3) .and. (subtype == 73) .and. (obstype == 7) .and. (codetype == 186)) then 
  groupid = 17
  reportype = 16043
end if
if ((bufrtype == 3) .and. (subtype == 75) .and. (obstype == 7) .and. (codetype == 186)) then 
  groupid = 17
  reportype = 16044
end if
if ((bufrtype == 2) .and. (subtype == 109) .and. (obstype == 5) .and. (codetype == 109)) then
  groupid = 17
  reportype = 16045
end if
if ((bufrtype == 2) .and. (subtype == 111) .and. (obstype == 5) .and. (codetype == 111)) then
  groupid = 17
  reportype = 16046
end if
if ((bufrtype == 0) .and. (subtype == 147) .and. (obstype == 1) .and. (codetype == 140)) then 
  groupid = 17
  reportype = 16065
end if
if ((bufrtype == 6) .and. (subtype == 125) .and. (obstype == 14) .and. (codetype == 3)) then 
  groupid = 26
  reportype = 25001
end if
if (present(accumulation_length)) then 
  if ((bufrtype == 0) .and. (subtype == 126) .and. (accumulation_length == 3600)) then 
    groupid = 40
    reportype = 39001
  end if
end if
if (present(accumulation_length)) then 
  if ((bufrtype == 0) .and. (subtype == 126) .and. (accumulation_length == 10800)) then 
    groupid = 40
    reportype = 39002
  end if
end if
if (present(accumulation_length)) then 
  if ((bufrtype == 0) .and. (subtype == 126) .and. (accumulation_length == 21600)) then 
    groupid = 40
    reportype = 39003
  end if
end if
if (present(accumulation_length)) then 
  if ((bufrtype == 0) .and. (subtype == 126) .and. (accumulation_length == 43200)) then 
    groupid = 40
    reportype = 39004
  end if
end if
if (present(accumulation_length)) then 
  if ((bufrtype == 0) .and. (subtype == 126) .and. (accumulation_length == 86400)) then 
    groupid = 40
    reportype = 39005
  end if
end if
if (present(product_type)) then 
  if ((sensor == 947) .and. (satid == 224) .and. &
  (bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206) .and. (product_type == 1)) then 
    groupid = 6
    reportype = 5059
  end if
end if
if (present(product_type)) then 
  if ((sensor == 947) .and. (satid == 224) .and. &
  (bufrtype == 3) .and. (subtype == 206) .and. (obstype == 7) .and. (codetype == 206) .and. (product_type == 11)) then 
    groupid = 6
    reportype = 5060
  end if
end if
if ((sensor == 10) .and. (satid == 60) .and. &
(bufrtype == 3) .and. (subtype == 207) .and. (obstype == 7) .and. (codetype == 206)) then
  groupid = 6
  reportype = 5067
  satinst = 10
end if
end subroutine map_reportype
