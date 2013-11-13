
domains = ["europe","e.asia","n.amer","nw.afr","arabia","india","indonesia","s.amer.n","c.afr","austnz","s.amer.s","s.afr","n.hem","tropics","s.hem","sw.europe","se.europe","n.europe","n.atl","n.pac"]
scores= ["rmsef","rmsep","sdef","sdep","mef","mep","ccaf","ccap","cctf","rmsav","rmsaf","sdav","sdaf","sdap"]
levels = [1000,850,700,500,300,200,100,50,30,10]
grid = [1.5,1.5]
resol = 120
z     = specifics( param = "z", level = levels, score = scores, domain = domains , grid=grid, resol=resol )
t     = specifics( param = "t", level = levels, score = scores, domain = domains , grid=grid, resol=resol )
u     = specifics( param = "u", level = levels, score = scores, domain = domains , grid=grid, resol=resol )
v     = specifics( param = "v", level = levels, score = scores, domain = domains , grid=grid, resol=resol )
ff    = specifics( param = "ff", level = levels, score = scores, domain = domains , grid=grid, resol=resol )
r     = specifics( param = "r", level = levels, score = scores, domain = domains , grid=grid, resol=resol )
sfc   = specifics( param = ["msl","10u","10v","10ff","2t"], levtype = "sfc", score = scores, domain = domains , grid=grid, resol=resol )

params = [z,t,u,v,ff,r,sfc]

if ("$FDB_STREAM" == "enda"):
    number={'number':0}
else:
    number={}

compute(
    specifics = params,
    forecast = forecast(
        date = $BASETIME,
        step = StepSequence(12,$FCLENGTH,12),
        Class = "$CLASS",
        stream = "$FDB_STREAM",
        expver = "$EXPVER",
        type = "fc",
        climatology = cpt.erai_climatology(),
        **number
    ),
    reference = analysis(
        Class = "$CLASS",
        stream="$FDB_STREAM",
        expver = "$EXPVER",
        type = "an",
        **number
    ),
    vstream = "rdx_an",
    overwrite = "yes",
)

domains = ["n.hem","tropics","s.hem","n.atl","n.pac"]
scores = ["rmsef","rmsep","sdef","sdep","mef","mep","ccaf","ccap","cctf","rmsav","rmsaf","sdav","sdaf","sdap"]
grid = [1.5,1.5]
resol = 120
waves = specifics( param = ["swh","mwp"], levtype = "sfc", score = scores, domain = domains , grid=grid, resol=resol )

compute(
    specifics = waves,
    forecast = forecast(
        date = $BASETIME,
        step = StepSequence(12,$FCLENGTH,12),
        Class = "$CLASS",
        stream = "$FDB_WSTREAM",
        expver = "$EXPVER",
        type = "fc",
        climatology = cpt.erai_wave_climatology(),
        **number
    ),
    reference = analysis(
        Class = "$CLASS",
        stream="$FDB_WSTREAM",
        expver = "$EXPVER",
        type = "an",
        **number
    ),
    vstream = "rdx_an",
    overwrite = "yes",
)

