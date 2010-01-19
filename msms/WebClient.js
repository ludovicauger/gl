// This code constitutes the client side of a web monitor for mini-SMS
// Graphics built on YAHOO User Interface library
// Ole Vignes, oct. 2006

var STSIG = [ 'unknown','complete','queued','submitted',
              'active','suspended','aborted','shutdown','halted' ];
var FGCOL = [ '#FFFFFF','#000000','#FFFFFF','#000000',
            '#000000','#000000','#FFFFFF','#FFFFFF','#000000' ];
var BGCOL = [ 'brown','#FFFF00','#0000FF','#00FFFF',
            '#00FF00','#FF8000','#FF0000','#000000','#FF00FF' ];
var STNUM = new Array();
for(var i=0; i<STSIG.length; i++) STNUM[STSIG[i]] = i;
var STATUS = new Array();
var STATE = new Array();
var TXTNODE = new Array();
var req, mbar, cmenu;
var rfint = 10000;
var tid = null;
var active = null;
var tailnode = null;
var tailpos = 0;
var cwin = null;
var cmData = [
  { text:"Resume" },
  { text:"Queue all" },
  { text:"Show log", url:"javascript:showLog()"},
  { text:"Show job", url:"javascript:showJob()"},
  { text:"Change status to ...", submenu: { id:"setstatus", itemdata:[
    { text:"unknown",   url:"javascript:set('unknown')" },
    { text:"complete",  url:"javascript:set('complete')" },
    { text:"queued",    url:"javascript:set('queued')" },
    { text:"submitted", url:"javascript:set('submitted')" },
    { text:"active",    url:"javascript:set('active')" },
    { text:"suspended", url:"javascript:set('suspended')" },
    { text:"aborted",   url:"javascript:set('aborted')" } ] }
  }
];

function initContextMenu() {
   tree.expandAll();
   for (var n in NODE) {
      var el = NODE[n].getLabelEl();
      if (el) TXTNODE.push(el);
   }
   tree.collapseAll();
   cmenu = new YAHOO.widget.ContextMenu("cm",{trigger:TXTNODE,itemdata:cmData});
   cmenu.subscribe("beforeShow", configContextMenu);
   cmenu.subscribe("hide", resetContextMenu);
   cmenu.render(document.body);
}

function configContextMenu() {
   var target = cmenu.contextEventTarget.href;
   var k = target.indexOf('#');
   var id = target.substring(k+1);
   var path = id.replace(/_/g,'\/');
   var stat = STATUS[id];
   var ITEMS = this.getItems();
   if (ITEMS.length == 5) {
      if (stat == STNUM['suspended']) {
	 ITEMS[0].cfg.setProperty('url',"javascript:status('"+path+"',-1)");
	 ITEMS[4].cfg.setProperty('disabled',true);
      } else {
	 ITEMS[0].cfg.setProperty('disabled',true);
      }
      if (NODE[id].children.length > 0) {
	 ITEMS[1].cfg.setProperty('url',"javascript:status('"+path+"',9)");
	 ITEMS[2].cfg.setProperty('disabled',true);
	 ITEMS[3].cfg.setProperty('disabled',true);
      } else {
	 ITEMS[1].cfg.setProperty('disabled',true);
      }
   } else {
      if (stat < ITEMS.length) {
	 ITEMS[stat].cfg.setProperty('disabled',true);
      }
   }
}

function resetContextMenu() {
   var ITEMS = this.getItems();
   for (var i=0; i<ITEMS.length; i++) {
      ITEMS[i].cfg.setProperty('disabled',false);
   }
}

function anyClick(event) {
   var target = YAHOO.util.Event.getTarget(event);
   if ( "href" in target && ! target.nextSibling ) {
      cmenu.hide();
      mbar.clearActiveItem(true);
   }
}

function sendRequest(url,async) {
   if (window.XMLHttpRequest) {
      req = new XMLHttpRequest();
      if (async) {
	 req.onreadystatechange = processReqChange;
      }
      req.open("GET",url,async);
      try {
	 req.send(null);
      } catch(e) {
	 alert("Could not connect to the mini-SMS server.");
	 return;
      }
      if (! async) {
	 processReqChange();
      }
   }
}

function processReqChange() {
   if (req.readyState == 4) {
      try {
         var status = req.status;
      } catch(e) {
         alert("The mini-SMS server seems to have closed the connection.");
         return;
      }
      if (req.status == 200) {
	 eval(req.responseText);
      } else {
         alert("XMLHttpRequest error:\n" + req.statusText);
      }
   }
}

function addNode(parent,name,type) {
   var pid = parent.replace(/\//g,'_');
   var pnd = NODE[pid];
   if (pid == '_') pid = '';
   var nid = pid + '_' + name;
   var nref = "#" + nid;
   var obj = { label: name, id: nid, href: nref };
   NODE[nid] = new YAHOO.widget.TextNode(obj,pnd,false);
}

function nodeClick(nd) {
   if (active) {
      var num = STATUS[active]
      var el = NODE[active].getLabelEl();
      if (el) {
         YAHOO.util.Dom.setStyle(el,'color',FGCOL[num]);
         YAHOO.util.Dom.setStyle(el,'backgroundColor',BGCOL[num]);
      }
   }
   var id = nd.data.id;
   var num = STATUS[id];
   var el = nd.getLabelEl();
   if (el) {
      YAHOO.util.Dom.setStyle(el,'color',BGCOL[num]);
      YAHOO.util.Dom.setStyle(el,'backgroundColor',FGCOL[num]);
   }
   active = id;
   var blog = document.getElementById("blog");
   var bjob = document.getElementById("bjob");
   if( NODE[active].children.length > 0 ) {
      blog.disabled = true;
      bjob.disabled = true;
   } else {
      blog.disabled = false;
      bjob.disabled = false;
   }
}

function setStatus(path,num) {
   var id = path.replace(/\//g,'_');
   var nd = NODE[id];
   var el = nd.getLabelEl();
   if (! el) return;
   var news = STSIG[num];
   if ( STATUS[id] != num ) {
      YAHOO.util.Dom.setStyle(el,'color',FGCOL[num]);
      YAHOO.util.Dom.setStyle(el,'backgroundColor',BGCOL[num]);
      if ( news == 'complete' || news == 'queued' ) {
         nd.collapse();
      } else {
         nd.expand();
      }
      if (id == tailnode) {
	 tailnode = null;
	 tailpos = 0;
      }
   }
   STATUS[id] = num;
}

function setRepeat(path,key,val,state) {
   var id = path.replace(/\//g,'_');
   var nd = NODE[id];
   if (nd === root) return;
   var el = nd.getLabelEl();
   if (! el) return;
   var parts = path.split('/');
   var name = parts.pop();
   el.innerHTML = name + ': ' + val;
}

function setMeter(path,meter,val) {
//   alert(path + " " + meter + " " + val);
}

function refresh() {
   if (tid) clearTimeout(tid);
   if (tailnode && tailpos > 0) {
      var path = tailnode.replace(/_/g,'\/');
      var uri = "_tail?t=" + path + "&p=" + tailpos;
      sendRequest(uri,false);
   }
   sendRequest('_state',true);
}

function exit() {
   var ok = confirm("Do you really want to stop mini-SMS?");
   if (ok) sendRequest('_ctrl/exit',false);
}

function status(path,num) {
   var uri = "_ctrl/set?t=" + path + "&s=" + num;
   sendRequest(uri,false);
}

function showFile(url) {
   top.right.location.href = url;
   tailnode = null;
}

function showJob() {
   if (!active) return;
   var path = active.replace(/_/g,'\/');
   top.right.location.href = "_job?t=" + path;
   tailnode = false;
}

function showLog() {
   if (!active) return;
   if (STATUS[active] == STNUM['active']) {
      tailnode = active;
      tailpos = 0;
   } else {
      tailnode = null;
   }
   var path = active.replace(/_/g,'\/');
   top.right.location.href = "_log?t=" + path;
}

function tailLog(atend,text) {
   if (!tailnode) return;
   if (text.length == 0) return;
   var pre = top.right.document.getElementById("_logtop");
   if (!pre) {
      alert('Internal error: cannot tail log file!');
      return;
   }
   pre.textContent = pre.textContent + text;
   var end = top.right.document.getElementById("_end");
   if (!end) return;
   top.right.scrollTo(0,end.offsetTop);
   if (atend) {
      end.style.border = "1px solid rgb(0,0,0)";
   }
}

function showColors() {
   if (cwin) {
      cwin.close();
      cwin = null;
   }
   cwin = top.open(null,"cpopup","width=100,height=220,resizable=yes");
   cwin.document.writeln('<html><body onunload="opener.cwin=null;">');
   cwin.document.writeln('<table border="0" cellspacing="0" cellpadding="0">');
   cwin.document.writeln('<th>Status colors');
   for(var i=0; i<STSIG.length; i++) {
      var line = '<tr><td align="center" style="font-family:sans-serif;' +
	 'font-size:12px;font-weight:bold;color:' + FGCOL[i] +
	 ';background-color:' + BGCOL[i] + ';"> ' + STSIG[i];
      cwin.document.writeln(line);
   }
   cwin.document.writeln('</table></body></html>');
}

function set(stat) {
   var target = cmenu.contextEventTarget.href;
   var k = target.indexOf('#');
   var path = target.substring(k+1).replace(/_/g,'\/');
   status(path,STNUM[stat]);
}

function setRFint() {
   var rfii = rfint / 1000;
   var rfio = prompt('Enter refresh interval (sec):',rfii);
   if ( rfio.match(/^\s*\d+\s*$/) ) {
      if (rfio < 3) rfio = 3;
      if (rfio > 600) rfio = 600;
      rfint = 1000*rfio;
   } else {
      alert("Bad input, refresh interval not changed!");
   }
}
