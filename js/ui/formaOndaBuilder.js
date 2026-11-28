// Editor independente de formas de onda. Os dados desta tela são apenas visuais;
// ainda não alimentam o modelo de projeto magnético.
const WAVE_UI = { source: "builder", csv: null, view: 0 };

function renderWaveWorkspace() {
  const root = document.getElementById("waveWorkspace");
  if (!root || root.dataset.ready) { drawWaveWorkspace(); return; }
  root.dataset.ready = "1";
  root.innerHTML = `
    <div class="wave-work">
      <div class="wave-intro"><h2>Forma de onda da corrente</h2><p>Monte uma corrente idealizada ou importe uma amostra. A visualização ainda não altera o cálculo do projeto.</p></div>
      <div class="wave-layout">
        <section class="wave-controls card"><div class="ch"><b>Entrada</b></div>
          <div class="wave-switch"><button type="button" data-source="builder" class="on">Builder</button><button type="button" data-source="csv">Importar CSV</button></div>
          <div data-pane="builder">
            <label class="wave-field">Modo<select id="wvMode"><option value="basic">Básico — amplitude fixa</option><option value="advanced">Avançado — com envoltória LF</option></select></label>
            <div id="wvAdvanced" hidden>
              <label class="wave-field">Envoltória<select id="wvEnv"><option value="ac">CA bipolar</option><option value="ripple">CC + ripple LF</option><option value="rect">CA retificada |sen|</option></select></label>
              <label class="wave-field">Frequência da envoltória (Hz)<input id="wvFlf" type="number" min="0.01" step="any" value="60"></label>
              <label class="wave-field">Nível CC / amplitude LF (A)<input id="wvOffset" type="number" step="any" value="0"></label>
              <label class="wave-field">Amplitude LF (A)<input id="wvAmp" type="number" min="0" step="any" value="5"></label>
            </div>
            <label class="wave-field">Forma HF<select id="wvShape"><option value="ccm">CCM triangular (nível + ripple)</option><option value="dcm">DCM triangular (pulsos)</option><option value="bcm">BCM triangular (fronteira)</option></select></label>
            <div id="wvCcm"><label class="wave-field">Nível médio HF (A)<input id="wvMean" type="number" step="any" value="5"></label><label class="wave-field">Ripple HF pico a pico (A)<input id="wvRipple" type="number" min="0" step="any" value="2"></label></div>
            <div id="wvPulse" hidden><label class="wave-field">Pico do pulso (A)<input id="wvPeak" type="number" min="0" step="any" value="10"></label><div id="wvDutyField"><label class="wave-field">Condução (% do período)<input id="wvDuty" type="number" min="1" max="100" step="1" value="50"></label></div><div id="wvBcmInfo" class="muted" hidden>BCM: condução fixa em 100% do período (corrente triangular retorna a zero no limite do ciclo).</div></div>
            <label class="wave-field">Frequência de comutação<select id="wvFmode"><option value="fixed">Fixa</option><option value="variable">Variável ao longo da envoltória</option></select></label>
            <div id="wvFfixed"><label class="wave-field">fsw (Hz)<input id="wvFsw" type="number" min="1" step="any" value="100000"></label></div>
            <div id="wvFvar" hidden><label class="wave-field">fsw mínima (Hz)<input id="wvFmin" type="number" min="1" step="any" value="50000"></label><label class="wave-field">fsw máxima (Hz)<input id="wvFmax" type="number" min="1" step="any" value="150000"></label><p class="muted">A frequência varia linearmente com o módulo normalizado da envoltória. Perfil ilustrativo, não específico de um conversor.</p></div>
          </div>
          <div data-pane="csv" hidden><label class="wave-file">Escolher arquivo CSV<input id="wvFile" type="file" accept=".csv,.txt,text/csv,text/plain"></label><label class="wave-field">Unidade do tempo<select id="wvUnit"><option value="1">segundos</option><option value="0.001">milissegundos</option><option value="0.000001">microssegundos</option><option value="0.000000001">nanossegundos</option></select></label><p class="muted">Duas colunas: tempo e corrente. Aceita cabeçalho e separadores vírgula, ponto e vírgula ou tabulação. Use ponto decimal em CSV separado por vírgula.</p><div id="wvCsvInfo" class="muted">Nenhum arquivo carregado.</div><div id="wvInference" class="wave-inference"></div></div>
        </section>
        <section class="wave-results"><div id="wvMetrics" class="wave-metrics"></div><div class="card wave-card"><div class="ch"><b>Período da envoltória</b><span class="muted">visão geral</span></div><canvas id="wvOverview" class="wave-canvas"></canvas></div><div class="card wave-card"><div class="ch"><b>Detalhe da comutação</b><label class="wave-phase">Posição na envoltória <input id="wvPhase" type="range" min="0" max="100" value="25"></label></div><canvas id="wvDetail" class="wave-canvas"></canvas></div><div class="wave-note" id="wvNote"></div></section>
      </div>
    </div>`;
  root.querySelectorAll("[data-source]").forEach(b => b.addEventListener("click", () => {
    WAVE_UI.source = b.dataset.source;
    root.querySelectorAll("[data-source]").forEach(x => x.classList.toggle("on", x === b));
    root.querySelectorAll("[data-pane]").forEach(p => p.hidden = p.dataset.pane !== WAVE_UI.source);
    drawWaveWorkspace();
  }));
  root.addEventListener("input", e => { if (e.target.id === "wvFile") return; drawWaveWorkspace(); });
  root.addEventListener("change", e => {
    if (e.target.id === "wvFile" && e.target.files[0]) readWaveCsv(e.target.files[0]);
    if (e.target.id === "wvUnit") drawWaveWorkspace();
  });
  drawWaveWorkspace();
}

function readWaveCsv(file) {
  const reader = new FileReader();
  reader.onload = () => {
    const text = String(reader.result || "").replace(/^\uFEFF/, "");
    const lines = text.split(/\r?\n/).filter(x => x.trim() && !x.trim().startsWith("#"));
    const sample = lines.slice(0, 10).join("\n");
    const sep = sample.includes(";") ? ";" : sample.includes("\t") ? "\t" : ",";
    const rows = []; let skipped = 0;
    for (const line of lines) {
      const c = line.split(sep); if (c.length < 2) continue;
      const parse = x => { let s = x.trim().replace(/["']/g, ""); if (sep !== ",") s = s.replace(",", "."); return Number(s); };
      const t = parse(c[0]), i = parse(c[1]); if (Number.isFinite(t) && Number.isFinite(i)) rows.push([t, i]); else skipped++;
    }
    rows.sort((a,b) => a[0]-b[0]);
    WAVE_UI.csv = rows.length >= 2 ? { name:file.name, rows, skipped } : null;
    drawWaveWorkspace();
  };
  reader.readAsText(file);
}

function waveNum(id, fallback=0) { const v = Number(document.getElementById(id)?.value); return Number.isFinite(v) ? v : fallback; }
function waveBuild() {
  const mode = document.getElementById("wvMode").value, envType = document.getElementById("wvEnv").value;
  const flf = Math.max(0.01, waveNum("wvFlf", 60)), offset = waveNum("wvOffset"), amp = Math.abs(waveNum("wvAmp", 5));
  const shape = document.getElementById("wvShape").value, fixed = document.getElementById("wvFmode").value === "fixed";
  const f0 = Math.max(1, waveNum("wvFsw", 100000)), fmin = Math.max(1, waveNum("wvFmin", 50000)), fmax = Math.max(fmin, waveNum("wvFmax", 150000));
  const duration = mode === "basic" ? 8 / f0 : 1 / flf;
  const env = t => mode === "basic" ? 1 : (envType === "ac" ? Math.sin(2*Math.PI*flf*t) : envType === "ripple" ? Math.sin(2*Math.PI*flf*t) : Math.abs(Math.sin(2*Math.PI*flf*t)));
  const current = t => {
    const e = env(t), mag = mode === "basic" ? 1 : (envType === "rect" ? e : Math.abs(e));
    const fs = fixed ? f0 : fmin + (fmax-fmin)*mag;
    // Integração numérica da frequência mantém a fase coerente quando fsw varia.
    const n = 32, dt=t/n; let cyc=0; for(let k=0;k<n;k++){const tk=(k+.5)*dt; const ek=env(tk), mk=mode === "basic"?1:(envType==="rect"?ek:Math.abs(ek)); cyc+=(fixed?f0:fmin+(fmax-fmin)*mk)*dt;}
    const ph = ((cyc%1)+1)%1;
    let base = (mode === "basic" ? waveNum("wvMean",5) : offset + amp*e);
    if (shape === "ccm") return base + waveNum("wvRipple",2)* (ph < .5 ? -1+4*ph : 3-4*ph)/2;
    const peak = (mode === "basic" ? waveNum("wvPeak",10) : offset+amp*e);
    const duty = shape === "bcm" ? 1 : Math.min(1,Math.max(.01,waveNum("wvDuty",50)/100));
    if(ph>=duty) return mode === "basic" ? 0 : offset;
    const q=ph/duty, pulseBase=mode === "basic"?0:offset; return pulseBase + (peak-pulseBase)*(q<.5?2*q:2*(1-q));
  };
  return {duration,flf,fsAt:t=>fixed?f0:fmin+(fmax-fmin)*(mode==="basic"?1:(envType==="rect"?env(t):Math.abs(env(t)))),current,mode,shape,envType};
}

function drawWaveWorkspace() {
  const root=document.getElementById("waveWorkspace"); if(!root?.dataset.ready) return;
  const advanced=document.getElementById("wvMode")?.value==="advanced";
  const adv=document.getElementById("wvAdvanced"), ccm=document.getElementById("wvCcm"), pulse=document.getElementById("wvPulse"), varOn=document.getElementById("wvFmode")?.value==="variable";
  if(adv) adv.hidden=!advanced;
  const isCcm=document.getElementById("wvShape")?.value==="ccm"; if(ccm)ccm.hidden=!isCcm;if(pulse)pulse.hidden=isCcm;
  const isBcm=document.getElementById("wvShape")?.value==="bcm", dutyField=document.getElementById("wvDutyField"),bcmInfo=document.getElementById("wvBcmInfo");if(dutyField)dutyField.hidden=isBcm;if(bcmInfo)bcmInfo.hidden=!isBcm;
  const fm=document.getElementById("wvFmode")?.value==="fixed"; const ff=document.getElementById("wvFfixed"),fv=document.getElementById("wvFvar");if(ff)ff.hidden=!fm;if(fv)fv.hidden=fm;
  const unit=Number(document.getElementById("wvUnit")?.value||1);
  let samples, duration, label, csvStats=null;
  if(WAVE_UI.source==="csv" && WAVE_UI.csv){
    samples=WAVE_UI.csv.rows.map(([t,i])=>[t*unit,i]);duration=samples[samples.length-1][0]-samples[0][0];label=WAVE_UI.csv.name;
    const stats=waveStats(samples),min=stats.min,max=stats.max,rms=stats.rms;csvStats=stats;
    document.getElementById("wvInference").innerHTML=waveInferenceHtml(inferWaveCsv(samples));
    document.getElementById("wvCsvInfo").textContent=`${label}: ${samples.length} amostras importadas; ${WAVE_UI.csv.skipped} linha(s) ignorada(s).`;
    document.getElementById("wvMetrics").innerHTML=`<span>mín. <b>${min.toPrecision(4)} A</b></span><span>máx. <b>${max.toPrecision(4)} A</b></span><span>RMS amostral <b>${rms.toPrecision(4)} A</b></span><span>duração <b>${duration.toPrecision(4)} s</b></span>`;
  } else if(WAVE_UI.source==="csv"){
    samples=[[0,0],[1,0]];duration=1;label="CSV";document.getElementById("wvCsvInfo").textContent="Nenhum CSV válido. São necessárias ao menos duas linhas numéricas.";document.getElementById("wvMetrics").innerHTML="";
  } else {
    const b=waveBuild();duration=b.duration;label="Builder";const count=Math.min(100000,Math.max(4000,Math.ceil(duration*Math.max(b.fsAt(0),b.fsAt(duration/2),b.fsAt(duration))*12)));samples=Array.from({length:count},(_,k)=>{const t=duration*k/(count-1);return[t,b.current(t)];});
    const stats=waveStats(samples),min=stats.min,max=stats.max,rms=stats.rms;
    const fmin=Math.min(...Array.from({length:200},(_,k)=>b.fsAt(duration*k/199))),fmax=Math.max(...Array.from({length:200},(_,k)=>b.fsAt(duration*k/199)));
    document.getElementById("wvMetrics").innerHTML=`<span>mín. <b>${min.toPrecision(4)} A</b></span><span>máx. <b>${max.toPrecision(4)} A</b></span><span>RMS estimado <b>${rms.toPrecision(4)} A</b></span><span>fsw <b>${(fmin/1000).toPrecision(4)}–${(fmax/1000).toPrecision(4)} kHz</b></span>`;
  }
  paintWave(document.getElementById("wvOverview"),waveThin(samples,50000));
  let zoom;
  if(WAVE_UI.source==="csv" && WAVE_UI.csv){const start=samples[0][0]+duration*waveNum("wvPhase",25)/100, width=Math.max(duration/30,1e-12);zoom=samples.filter(x=>x[0]>=start&&x[0]<=start+width);if(zoom.length<2)zoom=samples.slice(-Math.min(300,samples.length));zoom=waveThin(zoom,8000);}
  else {const b=waveBuild(), phase=waveNum("wvPhase",25)/100, center=b.duration*phase, span=b.mode==="basic"?Math.min(b.duration,5/b.fsAt(center)):Math.max(5/b.fsAt(center),b.duration/150);const n=1200;zoom=Array.from({length:n},(_,k)=>{const t=Math.max(0,Math.min(b.duration,center-span/2+span*k/(n-1)));return[t,b.current(t)];});}
  paintWave(document.getElementById("wvDetail"),zoom);
  const note=document.getElementById("wvNote"); if(note) note.textContent=WAVE_UI.source==="csv"?(csvStats&&csvStats.min===0&&csvStats.max===0?`O arquivo foi importado, mas todas as correntes são 0 A. O intervalo cobre ${(duration*1e9).toPrecision(4)} ns; confira se o CSV inclui o trecho de condução e se a unidade do tempo está correta.`:"CSV exibido com o tempo convertido pela unidade selecionada. O RMS mostrado é calculado diretamente das amostras; não há interpolação nem integração no projeto."):"Builder ilustrativo: define uma forma HF e, no modo avançado, modula sua envoltória. A fsw variável segue o perfil linear indicado nos controles. Estes dados ainda não entram no cálculo do indutor.";
}

function fftPeak(values, sampleRate, minHz=0, maxHz=sampleRate/2, minBin=2) {
  let size=1;while(size<values.length&&size<65536)size*=2;if(size<256||values.length>size||!(sampleRate>0))return NaN;
  const re=new Float64Array(size),im=new Float64Array(size);let mean=0;for(let i=0;i<values.length;i++)mean+=values[i];mean/=values.length;
  for(let i=0;i<values.length;i++)re[i]=(values[i]-mean)*(values.length>1?0.5-0.5*Math.cos(2*Math.PI*i/(values.length-1)):1);
  for(let i=1,j=0;i<size;i++){let bit=size>>1;for(;j&bit;bit>>=1)j^=bit;j^=bit;if(i<j){let t=re[i];re[i]=re[j];re[j]=t;t=im[i];im[i]=im[j];im[j]=t;}}
  for(let len=2;len<=size;len<<=1){const angle=-2*Math.PI/len,wr0=Math.cos(angle),wi0=Math.sin(angle);for(let base=0;base<size;base+=len){let wr=1,wi=0;for(let j=0;j<len/2;j++){const a=base+j,b=a+len/2,tr=wr*re[b]-wi*im[b],ti=wr*im[b]+wi*re[b];re[b]=re[a]-tr;im[b]=im[a]-ti;re[a]+=tr;im[a]+=ti;const next=wr*wr0-wi*wi0;wi=wr*wi0+wi*wr0;wr=next;}}}
  const binMin=Math.max(minBin,Math.ceil(minHz*size/sampleRate)),binMax=Math.min(size/2-1,Math.floor(maxHz*size/sampleRate));if(binMax<=binMin)return NaN;
  let peak=binMin,magnitude=0;const mags=new Float64Array(binMax+2),band=[];for(let k=binMin-1;k<=binMax+1;k++)mags[k]=Math.hypot(re[k],im[k]);
  for(let k=binMin;k<=binMax;k++){band.push(mags[k]);if(mags[k]>magnitude){magnitude=mags[k];peak=k;}}if(!(magnitude>0))return NaN;
  band.sort((a,b)=>a-b);const floor=band[Math.floor(band.length/2)];if(!(floor>0)||magnitude/floor<8)return NaN;
  const a=Math.log(Math.max(mags[peak-1],1e-300)),b=Math.log(Math.max(mags[peak],1e-300)),c=Math.log(Math.max(mags[peak+1],1e-300)),den=a-2*b+c;
  const shift=den?Math.max(-.5,Math.min(.5,.5*(a-c)/den)):0;return (peak+shift)*sampleRate/size;
}

function inferWaveCsv(points) {
  const n=points.length, dtValues=[];let minI=Infinity,maxI=-Infinity,meanI=0;const dtStep=Math.max(1,Math.floor(n/100000));
  for(let i=0;i<n;i++){minI=Math.min(minI,points[i][1]);maxI=Math.max(maxI,points[i][1]);meanI+=points[i][1];if(i&&i%dtStep===0){const dt=points[i][0]-points[i-1][0];if(dt>0&&Number.isFinite(dt))dtValues.push(dt);}}
  const median=a=>{if(!a.length)return NaN;const s=a.slice().sort((x,y)=>x-y),m=Math.floor(s.length/2);return s.length%2?s[m]:(s[m-1]+s[m])/2;};
  const dt=median(dtValues),sampleRate=1/dt,range=maxI-minI,eps=Math.max(range*1e-7,1e-15),extrema=[];let lastSign=0,lastExt=null;
  for(let i=1;i<n;i++){
    const d=points[i][1]-points[i-1][1],sign=Math.abs(d)<=eps?0:(d>0?1:-1);
    if(!sign)continue;
    if(lastSign&&sign!==lastSign){const x=points[i-1];if(!lastExt||Math.abs(x[1]-lastExt.i)>=range*.005){extrema.push({t:x[0],i:x[1]});lastExt=x;}}
    lastSign=sign;
  }
  const fftRates=[],win=Math.min(32768,2**Math.floor(Math.log2(n))),windowStarts=[.1,.3,.5,.7,.9].map(frac=>Math.max(0,Math.min(n-win,Math.floor((n-win)*frac))));
  for(const start of [...new Set(windowStarts)]){const values=points.slice(start,start+win).map(p=>p[1]),f=fftPeak(values,sampleRate,3*sampleRate/win);if(Number.isFinite(f))fftRates.push(f);}
  const sortedF=fftRates.slice().sort((a,b)=>a-b),q=(a,p)=>a.length?a[Math.min(a.length-1,Math.floor((a.length-1)*p))]:NaN,fsMedian=median(sortedF);
  let envelope=[],fEnv=NaN,envelopeKind="não identificada";
  let hfRipple=NaN,conduction=NaN,envMin=NaN,envMax=NaN;
  if(Number.isFinite(fsMedian)&&fsMedian>0&&dt>0){
    const cycle=1/fsMedian,tEnd=points[n-1][0],tStart=points[0][0];let idx=0;
    for(let start=tStart;start+cycle<=tEnd&&envelope.length<20000;start+=cycle){while(idx<n&&points[idx][0]<start)idx++;const first=idx;let j=idx,lo=Infinity,hi=-Infinity,sum=0,count=0;while(j<n&&points[j][0]<start+cycle){const v=points[j][1];lo=Math.min(lo,v);hi=Math.max(hi,v);sum+=v;count++;j++;}idx=j;if(count){let above=0,threshold=lo+(hi-lo)*.05;for(let k=first;k<j;k++)if(points[k][1]>threshold)above++;envelope.push({t:start,pp:hi-lo,mean:sum/count,peak:hi,valley:lo,occupied:above/count});}}
    if(envelope.length){hfRipple=median(envelope.map(x=>x.pp));conduction=median(envelope.map(x=>x.occupied));envMin=Math.min(...envelope.map(x=>x.mean));envMax=Math.max(...envelope.map(x=>x.mean));}
    if(envelope.length>=8){const track=envelope.map(x=>x.mean),amin=Math.min(...track),amax=Math.max(...track),variation=amax-amin,peaks=[];fEnv=fftPeak(track,fsMedian,0,Math.min(2000,fsMedian/20),1);if(fEnv*track.length/fsMedian<1.5)fEnv=NaN;for(let i=1;i+1<track.length;i++)if(track[i]>=track[i-1]&&track[i]>track[i+1]&&track[i]>amin+variation*.2)peaks.push(i);
      const periods=[];for(let i=1;i<peaks.length;i++)periods.push(peaks[i]-peaks[i-1]);const cycleCount=median(periods);if(!Number.isFinite(fEnv)&&periods.length>=2&&Number.isFinite(cycleCount)&&cycleCount>0)fEnv=fsMedian/cycleCount;
      const modulated=variation>Math.max(amax*.05,range*.01);
      if(!modulated)envelopeKind=minI<0&&maxI>0?"CA bipolar, sem envoltória LF detectável":"amplitude HF aproximadamente constante";
      else if(amin< -Math.abs(amax)*.02&&amax>Math.abs(amin)*.02)envelopeKind="CA bipolar provável";
      else if(amax>0&&amin<amax*.15&&peaks.length>=2)envelopeKind="CA retificada |sen| provável";
      else envelopeKind="CC + ripple LF provável";
    }
  }
  const duration=points[n-1][0]-points[0][0],coverageCycles=Number.isFinite(fsMedian)?duration*fsMedian:NaN;
  return {sampleRate,fsMin:q(sortedF,0),fsMax:q(sortedF,1),fsMedian, fEnv,envelopeKind,extrema:extrema.length,cycles:envelope.length,dt,meanI:meanI/n,hfRipple,conduction,envMin,envMax,duration,coverageCycles,fftWindows:fftRates.length};
}

function waveInferenceHtml(x) {
  const fmt=v=>!Number.isFinite(v)?"não identificada":v>=1e6?`${(v/1e6).toPrecision(4)} MHz`:v>=1e3?`${(v/1000).toPrecision(4)} kHz`:`${v.toPrecision(4)} Hz`;
  const fenv=Number.isFinite(x.fEnv)?fmt(x.fEnv):"não identificada";
  const fs=x.fsMin&&x.fsMax?`${fmt(x.fsMin)} – ${fmt(x.fsMax)}`:"não identificada (sem pico periódico confiável no espectro)";
  const ripple=Number.isFinite(x.hfRipple)?`${x.hfRipple.toPrecision(4)} A p-p`:"não identificada";
  const duty=Number.isFinite(x.conduction)?`${(100*x.conduction).toPrecision(4)}%`:"não identificada";
  const envRange=Number.isFinite(x.envMin)?`${x.envMin.toPrecision(4)} a ${x.envMax.toPrecision(4)} A`:"não identificada";
  const cycles=Number.isFinite(x.coverageCycles)?x.coverageCycles.toPrecision(4):"não identificável";
  return `<b>Parâmetros estimados por FFT</b><div>fsw: <strong>${fs}</strong></div><div>Envoltória: <strong>${x.envelopeKind}</strong>; repetição estimada: <strong>${fenv}</strong>; faixa: <strong>${envRange}</strong></div><div>Corrente média: <strong>${x.meanI.toPrecision(4)} A</strong>; ripple HF típico: <strong>${ripple}</strong></div><div>Ocupação acima do vale + 5% do ripple: <strong>${duty}</strong></div><div>Amostragem: <strong>${Number.isFinite(x.sampleRate)?fmt(x.sampleRate):"não identificada"}</strong>; ciclos no arquivo: <strong>${cycles}</strong>; janelas FFT válidas: ${x.fftWindows}</div><small>FFT com janela Hann em trechos do arquivo; poucos ciclos, transitórios, ruído ou amostragem irregular podem afetar as estimativas.</small>`;
}

function paintWave(canvas, points) {
  if(!canvas||!points?.length)return;const w=Math.max(320,canvas.clientWidth||640),h=240,dpr=window.devicePixelRatio||1;canvas.width=w*dpr;canvas.height=h*dpr;canvas.style.height=h+"px";const c=canvas.getContext("2d");c.scale(dpr,dpr);c.clearRect(0,0,w,h);
  const pad={l:54,r:14,t:14,b:30};let ymin=0,ymax=0;for(const p of points){ymin=Math.min(ymin,p[1]);ymax=Math.max(ymax,p[1]);}if(ymin===ymax){ymin-=1;ymax+=1;}const margin=(ymax-ymin)*.08;ymin-=margin;ymax+=margin;const t0=points[0][0],t1=points[points.length-1][0]||1;
  c.font='11px "IBM Plex Mono",monospace';c.lineWidth=1;c.strokeStyle="#e5e9f0";c.fillStyle="#667085";
  for(let k=0;k<=4;k++){const y=pad.t+(h-pad.t-pad.b)*k/4;c.beginPath();c.moveTo(pad.l,y);c.lineTo(w-pad.r,y);c.stroke();c.fillText((ymax-(ymax-ymin)*k/4).toPrecision(3),4,y+4);}
  const yzero=pad.t+(ymax/(ymax-ymin))*(h-pad.t-pad.b);c.strokeStyle="#475569";c.lineWidth=1.4;c.setLineDash([5,3]);c.beginPath();c.moveTo(pad.l,yzero);c.lineTo(w-pad.r,yzero);c.stroke();c.setLineDash([]);c.fillStyle="#334155";c.fillText("0 A",4,yzero-4);
  c.strokeStyle="#2563a6";c.lineWidth=1.7;c.beginPath();points.forEach((p,i)=>{const x=pad.l+(p[0]-t0)/(t1-t0||1)*(w-pad.l-pad.r),y=pad.t+(ymax-p[1])/(ymax-ymin)*(h-pad.t-pad.b);if(i===0)c.moveTo(x,y);else c.lineTo(x,y);});c.stroke();
  c.fillStyle="#667085";c.fillText(`${(t0).toPrecision(3)} s`,pad.l,h-8);c.textAlign="right";c.fillText(`${t1.toPrecision(3)} s`,w-pad.r,h-8);c.textAlign="left";c.fillText("A",pad.l-18,pad.t+4);
}

function waveStats(points) {
  let min=Infinity,max=-Infinity,sum=0;
  for(const p of points){const v=p[1];if(v<min)min=v;if(v>max)max=v;sum+=v*v;}
  return {min,max,rms:Math.sqrt(sum/Math.max(1,points.length))};
}

// Reduz o número de vértices preservando mínimo e máximo de cada bloco;
// isso mantém picos estreitos visíveis e evita travar com CSVs extensos.
function waveThin(points, limit) {
  if(points.length<=limit)return points;
  const buckets=Math.max(1,Math.floor(limit/2)), step=points.length/buckets, out=[];
  for(let b=0;b<buckets;b++){
    const a=Math.floor(b*step),z=Math.min(points.length,Math.floor((b+1)*step));let lo=a,hi=a;
    for(let i=a+1;i<z;i++){if(points[i][1]<points[lo][1])lo=i;if(points[i][1]>points[hi][1])hi=i;}
    if(lo<hi)out.push(points[lo],points[hi]);else if(hi<lo)out.push(points[hi],points[lo]);else out.push(points[lo]);
  }
  return out;
}
