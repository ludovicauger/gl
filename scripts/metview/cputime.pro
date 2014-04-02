;--------------------------------------------------------------------
;--------------------------------------------------------------------
;Filename: CPUTime.pro
;--------------------------------------------------------------------
;Description:   Recorder the computational time so far, and convert
;               that into a string in the unit of minutes
;Program List:  CPUTime
;Author:        King-Fai Li, Caltech ESE

;--------------------------------------------------------------------
;Procedure: CPUTime
;--------------------------------------------------------------------
;Description:   Recorder the computational time so far, and convert
;               that into a string in the unit of minutes
;Algorithms:    Get the time difference (in seconds) from when the 
;               routine is called, and convert that into minutes,
;               and finally a string.
;Arguments:     tstart - the time at which the routine is called
;Returns:       string of the time difference in minutes
;Inputs:        None
;Outputs:       None
;COMMON Blocks: None
;Limitations:   None
;Known Errors:  None
;Author:        King-Fai Li, Caltech ESE
;Modification History:
;     Feb 25, 2007 - Created by King-Fai Li
;     Mar  2, 2007 - Modified the format into hh:mm:ss
;     Sep 30, 2009 - Added COMMON Block

FUNCTION CPUTime
COMMON CPUTime_, tstart

IF N_ELEMENTS(tstart) EQ 0 THEN BEGIN
  PRINT, '  %% CPUTime : Computation starts at '+SYSTIME()
  tstart=SYSTIME(1)
ENDIF

;* Seconds *;
cpu_time = SYSTIME(1) - tstart
ss = FIX(cpu_time MOD 60)

;* Minutes *;
cpu_time = (cpu_time - ss)/60.
mm = FIX(cpu_time MOD 60)

;* Hours *;
cpu_time = (cpu_time - mm)/60.
hh = FIX((cpu_time))

;* Output string *;
output_str = STRING(hh,FORMAT="(I2)") + ":" + $
             STRING(mm,FORMAT="(I2)") + ":" + $
             STRING(ss,FORMAT="(I2)")

RETURN, output_str
END
