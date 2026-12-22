'use strict';
function createGuide($,element,jump,root){
  const model=$('model'),controls=$('choices'),caption=$('caption');
  const lessons={
    foliation:['Every invertible matrix A defines a canonical Hamiltonian leaf','The Darboux leaf and Jacobi shell','exact semi-conjugacy',
      'For any invertible matrix \\(A \\in \\mathrm{GL}_n(\\mathbb{R})\\), the real-analytic Hamiltonian \\(H_A(\\theta,\\rho) = -\\sum \\log\\rho_i - 2\\log|\\det(C(\\theta)A + S(\\theta))|\\) governs a canonical \\(n\\)-DOF flow on \\(\\Omega_A\\) whose image under \\(\\Phi_A\\) solves \\(\\dot X = \\operatorname{off}(X^2)\\) identically.',
      'Scaling the momenta \\(\\rho \\mapsto \\alpha\\rho\\) shifts \\(H_A\\) by exactly \\(-n\\log\\alpha\\) (Proposition 2.1). For even \\(n = 2m\\), Jacobi’s complementary minor identity locks every bipartition determinant to \\(\\det(X_{IJ}) = \\pm e^{H_A/2}\\det(A_{J^c I^c})\\).',
      'prop:hadamard-spectrum'],
    spectrum:['The Hadamard matrix fixes all transverse frequencies','Floquet multipliers of S₄(a, b, c₀)','exact spectrum',
      'On the complex-structure equilibrium manifold \\(\\mathcal{E}_{2m} = \\{X^2 = -c^2 I_{2m}\\}\\), the symmetric matrix \\(H_\\circ = -(X \\circ X^T)\\) has row sum \\(c^2\\) and determines the exact purely imaginary spectrum \\(\\omega_k = \\sqrt{2(c^2 - \\lambda_k)}\\).',
      'At \\(n = 4\\), \\(S_4(a,b,c_0)\\) gives closed-form frequencies \\(2\\sqrt{b^2+c_0^2}, 2\\sqrt{a^2+c_0^2}, 2\\sqrt{a^2+b^2}\\). Varying the angle on the sphere moves the three Floquet pairs \\(e^{\\pm i\\pi\\omega_k}\\) around the unit circle; the rational Pythagorean point \\((2/7,3/7,6/7)\\) stays well clear of all \\(|k|_1 \\le 4\\) resonances.',
      'lem:zariski-full-rank'],
    zariski:['One chord breaks the alternating sign chain','Zariski-open full rank witness','exact elimination',
      'To push positive-measure KAM tori from each \\(2n\\)-dimensional leaf \\(\\Omega_A\\) into the full \\(n(n-1)\\)-dimensional matrix space \\(V\\), the differential \\(D_{(\\theta,\\rho)}\\Phi_A\\) must have full rank \\(2n\\) on a Zariski-open dense set.',
      'For every \\(n \\ge 6\\) and \\(\\alpha \\ne 0\\), the single invertible witness \\(X = C_n + \\alpha E_{1,5}\\) separates all \\(2n\\) columns in three steps: distance-2 entries \\((k-1,k+1)\\) kill \\(b_k\\), cyclic edges \\((k,k+1)\\) force \\(a_k = (-1)^{k-1}a_1\\), and the even-hop chord \\((1,5)\\) forces \\(2\\alpha a_1 = 0\\).',
      'thm:all-even-n-refutation'],
    decoupling:['Every even dimension decouples into 4-DOF and 6-DOF blocks','Block-diagonal Kolmogorov transfer','exact decomposition',
      'Every even integer \\(n = 2m \\ge 8\\) writes as \\(4k\\) or \\(4k+6\\). At a block-diagonal \\(A_0 = \\operatorname{diag}(S_4^{-1}, \\dots)\\), the Hamiltonian \\(H_{A_0}\\) splits into completely uncoupled \\(4\\)-DOF and \\(6\\)-DOF canonical blocks.',
      'Because both explicit rational witnesses \\(S_4\\) and \\(S_6\\) have strictly positive Kolmogorov Hessian determinants (Proposition 5.3), their product Birkhoff normal form is Kolmogorov non-degenerate. Perturbing \\(A\\) into an open neighborhood \\(\\mathcal{U}\\) preserves a \\(C^0\\)-continuous family of tori, and Fubini over a transverse \\((N - 2n)\\)-dimensional slice sweeps out positive \\(N\\)-dimensional Lebesgue measure in \\(V\\).',
      'thm:global-hamiltonian-foliation']
  };
  const blue='var(--blue)',red='var(--rust)',ink='var(--ink)',soft='var(--muted)',rule='var(--rule)',paper='var(--paper)';
  let scene,state,identify;
  const {PI,sin,cos,sqrt,abs,round,log,exp}=Math;
  const path=(d,c=blue,w=2,fill='none',extra='')=>`<path d="${d}" stroke="${c}" stroke-width="${w}" fill="${fill}" ${extra}/>`;
  const line=(x,y,X,Y,c=soft,w=1,dash='')=>path(`M${x} ${y} L${X} ${Y}`,c,w,'none',dash?`stroke-dasharray="${dash}"`:'');
  const dot=(x,y,r,c=blue,f=c,extra='')=>`<circle cx="${x}" cy="${y}" r="${r}" stroke="${c}" stroke-width="1.6" fill="${f}" ${extra}/>`;
  const text=(x,y,t,c=ink,form='',scope='',extra='')=>`<text x="${x}" y="${y}" fill="${c}" data-form-key="${form}" data-section="${scope}" ${extra}>${t}</text>`;
  const it=s=>`<tspan font-style="italic">${s}</tspan>`;
  const sub=s=>`<tspan baseline-shift="sub" font-size="72%">${s}</tspan>`;
  const sup=s=>`<tspan baseline-shift="super" font-size="72%">${s}</tspan>`;

  function mark(){
    if(!identify)return;
    for(const el of model.querySelectorAll('text[data-section]:not([data-section=""])')){
      identify(el,el.dataset.formKey,'sec:'+el.dataset.section);
    }
  }
  function picture(h,g,desc,tableHtml=''){
    model.innerHTML=`<svg viewBox="0 0 390 ${h}" role="img" aria-label="${desc}">${g}</svg>${tableHtml}`;
    mark();
  }
  function slider(name,min,max,step,format,paint){
    const label=element('label','','track'),input=element('input'),out=element('output'),title=element('span');
    title.innerHTML=name;
    Object.assign(input,{type:'range',min,max,step,value:state});
    function update(){state=+input.value;out.value=format(state);paint(state)}
    input.oninput=update;
    label.append(title,input,out);controls.append(label);update();
  }
  function choose(names,paint){
    const buttons=names.map((name,i)=>{
      const b=element('button',name);
      b.onclick=()=>select(i);controls.append(b);return b;
    });
    function select(i){
      state=i;buttons.forEach((b,j)=>b.setAttribute('aria-pressed',String(i===j)));paint(i);
    }
    select(state);
  }

  function paintFoliation(alpha){
    const Hval=-4*log(alpha), detFactor=exp(Hval/2);
    // Draw canonical leaf (theta, rho) -> isoenergetic shell -> determinant level
    let g='';
    // Axes for (theta, rho) phase cylinder
    g+=line(35,165,180,165,soft,1)+line(35,30,35,165,soft,1);
    g+=text(182,169,it('θ'),soft,'\\theta','intro','text-anchor="start"');
    g+=text(35,22,it('ρ'),soft,'\\rho','intro');
    // Draw reference torus (alpha = 1) dashed and scaled torus solid
    const yRef=112, yCur=140-56*(alpha-0.5);
    const amp=8*(0.6+0.4*alpha);
    let dRef='',dCur='';
    for(let i=0;i<=60;i++){
      const u=i/60, x=42+130*u;
      const yr=yRef-8*sin(2*PI*u);
      const yc=yCur-amp*sin(2*PI*u);
      dRef+=(i?' L':'M')+x.toFixed(1)+' '+yr.toFixed(1);
      dCur+=(i?' L':'M')+x.toFixed(1)+' '+yc.toFixed(1);
    }
    g+=path(dRef,soft,1.3,'none','stroke-dasharray="4 3"');
    g+=path(dCur,blue,2.2);
    g+=text(108,yRef+22,'α = 1 (H = 0)',soft);
    g+=text(108,Math.max(32,yCur-amp-7),'α = '+alpha.toFixed(2),blue,'\\alpha','foliation');

    // Arrow Phi_A to right panel
    g+=line(195,98,236,98,ink,1.6)+path('M230 93 L238 98 L230 103',ink,1.6);
    g+=text(216,88,'Φ'+sub('A'),ink,'\\Phi_A','intro');

    // Right panel: determinant shell bar (monotonic across alpha in [0.5, 2.0])
    g+=`<rect x="252" y="34" width="118" height="126" rx="4" fill="none" stroke="${rule}" stroke-width="1.2"/>`;
    g+=text(311,52,'Jacobi shell',ink);
    g+=text(311,72,'det(X'+sub('IJ')+')',blue,'X','intro');
    const barW=16+22*detFactor;
    g+=`<rect x="${(311-barW/2).toFixed(1)}" y="86" width="${barW.toFixed(1)}" height="18" rx="2" fill="${red}" fill-opacity=".22" stroke="${red}" stroke-width="1.4"/>`;
    g+=text(311,126,'e'+sup('H/2')+' = '+detFactor.toFixed(3),red);
    g+=text(311,146,'H'+sub('A')+' = '+Hval.toFixed(3),soft,'H_A','intro');

    const tbl=`<table class="readout"><tr><th>Momentum scale α</th><td>${alpha.toFixed(2)}</td></tr>`+
      `<tr><th>Euler shift H<sub>A</sub>(θ, αρ) − H<sub>A</sub>(θ, ρ) = −4 log α</th><td>${Hval.toFixed(4)}</td></tr>`+
      `<tr class="accent"><th>Bipartition determinant factor e<sup>H<sub>A</sub>/2</sup> = α<sup>−2</sup></th><td>${detFactor.toFixed(4)}</td></tr></table>`;
    picture(182,g,'Canonical leaf (theta, rho) scaled by alpha and its image on the Jacobi determinant shell',tbl);
    caption.innerHTML='Scaling all momenta by α shifts H<sub>A</sub> by −n log α (here n = 4) and scales every bipartition determinant det(X<sub>IJ</sub>) by e<sup>H<sub>A</sub>/2</sup> = α<sup>−n/2</sup>.';
  }

  function paintSpectrum(deg){
    // Parametrize (a, b, c0) on S^2 passing through Pythagorean (2/7, 3/7, 6/7) at deg = arctan(2/3) ~= 33.69 deg
    const rad=deg*PI/180;
    const c0=6/7;
    const r=sqrt(1-c0*c0); // sqrt(13)/7
    const a=r*sin(rad), b=r*cos(rad);
    const w=[2*sqrt(b*b+c0*c0), 2*sqrt(a*a+c0*c0), 2*sqrt(a*a+b*b)];
    // Compute exact min dist((k . w)/2, Z) for 1 <= |k|_1 <= 4
    let minRes=1e9;
    for(let k1=-4;k1<=4;k1++)for(let k2=-4;k2<=4;k2++)for(let k3=-4;k3<=4;k3++){
      const L=abs(k1)+abs(k2)+abs(k3);
      if(L<1||L>4)continue;
      const v=(k1*w[0]+k2*w[1]+k3*w[2])/2;
      const d=abs(v-round(v));
      if(d<minRes)minRes=d;
    }
    const cx=195, cy=100, R=72;
    let g=`<circle cx="${cx}" cy="${cy}" r="${R}" fill="none" stroke="${rule}" stroke-width="1.4"/>`;
    g+=line(cx-R-14,cy,cx+R+14,cy,soft,1,'3 3')+line(cx,cy-R-14,cx,cy+R+14,soft,1,'3 3');
    g+=text(cx+R+20,cy+4,'+1',soft,'','','text-anchor="start"');
    g+=text(cx-R-18,cy+4,'−1',soft,'','','text-anchor="end"');
    const cols=[blue,red,ink];
    w.forEach((wk,idx)=>{
      const ang=PI*wk;
      const x=cx+R*cos(ang), yUp=cy-R*abs(sin(ang)), yDn=cy+R*abs(sin(ang));
      g+=line(cx,cy,x,yUp,cols[idx],1.3,'3 2')+line(cx,cy,x,yDn,cols[idx],1.3,'3 2');
      g+=dot(x,yUp,4.2,cols[idx],paper)+dot(x,yDn,4.2,cols[idx],cols[idx]);
      const lx=cx+(R+16)*cos(ang), ly=cy-(R+16)*abs(sin(ang))-(abs(sin(ang))<0.25?10:0);
      g+=text(lx,ly+4,'ω'+sub(String(idx+1)),cols[idx],'\\omega_k','jacobi-hadamard');
    });
    const tbl=`<table class="readout"><tr><th>(a, b, c<sub>0</sub>) with c<sub>0</sub> = 6/7</th><td>(${a.toFixed(3)}, ${b.toFixed(3)}, ${c0.toFixed(3)})</td></tr>`+
      `<tr><th>Frequencies (ω<sub>1</sub>, ω<sub>2</sub>, ω<sub>3</sub>)</th><td>(${w[0].toFixed(4)}, ${w[1].toFixed(4)}, ${w[2].toFixed(4)})</td></tr>`+
      `<tr class="accent"><th>Min |k|<sub>1</sub> ≤ 4 resonance distance</th><td>${minRes.toFixed(5)}</td></tr></table>`;
    picture(200,g,'Unit circle showing the three pairs of transverse Floquet multipliers exp(+- i pi omega_k) for S_4(a, b, c_0)',tbl);
    caption.innerHTML='At φ = 33.69° (the rational sphere point (2/7, 3/7, 6/7) from the Pythagorean quadruple (2,3,6,7)), all three Floquet pairs lie strictly on S<sup>1</sup> and avoid every |k|<sub>1</sub> ≤ 4 resonance (gap 0.01153).';
  }

  function arrow(x1,y1,x2,y2,c=soft,w=1.3,dash=''){
    const dx=x2-x1, dy=y2-y1, L=sqrt(dx*dx+dy*dy)||1;
    const ux=dx/L, uy=dy/L;
    const sx=x1+12*ux, sy=y1+12*uy, ex=x2-12*ux, ey=y2-12*uy;
    const hx1=ex-6*ux-3*uy, hy1=ey-6*uy+3*ux, hx2=ex-6*ux+3*uy, hy2=ey-6*uy-3*ux;
    return line(sx,sy,ex,ey,c,w,dash)+path(`M${hx1.toFixed(1)} ${hy1.toFixed(1)} L${ex.toFixed(1)} ${ey.toFixed(1)} L${hx2.toFixed(1)} ${hy2.toFixed(1)}`,c,w);
  }

  function paintZariski(stepIdx){
    const n=6, cx=108, cy=98, R=64;
    const pts=[];
    for(let k=0;k<n;k++){
      const ang=-PI/2 + 2*PI*k/n;
      pts.push([cx+R*cos(ang), cy+R*sin(ang)]);
    }
    let g='';
    // Directed cyclic edges (k, k+1)
    for(let k=0;k<n;k++){
      const [x1,y1]=pts[k], [x2,y2]=pts[(k+1)%n];
      const hi=(stepIdx===1);
      g+=arrow(x1,y1,x2,y2,hi?blue:soft,hi?2.2:1.3);
    }
    // Step 0: directed distance-2 dashed chords (k-1, k+1)
    if(stepIdx===0){
      for(let k=0;k<n;k++){
        const [x1,y1]=pts[(k+n-1)%n], [x2,y2]=pts[(k+1)%n];
        g+=arrow(x1,y1,x2,y2,red,1.7,'5 3');
      }
    }
    // Directed chord (1, 5) -> indices 0 to 4
    const hiChord=(stepIdx===2);
    g+=arrow(pts[0][0],pts[0][1],pts[4][0],pts[4][1],hiChord?red:ink,hiChord?2.6:1.4,hiChord?'':'2 3');
    // Nodes
    pts.forEach(([x,y],k)=>{
      g+=dot(x,y,11,ink,paper)+text(x,y+4,String(k+1),ink);
    });
    // Right-hand summary
    const labels=[
      ['Step 1: (k−1, k+1)','Only W'+sub('k')+' hits (k−1, k+1)','⇒ b'+sub('1')+' = … = b'+sub('n')+' = 0'],
      ['Step 2: (k, k+1)','a'+sub('k')+' + a'+sub('k+1')+' = 0 on cycle','⇒ a'+sub('k')+' = (−1)'+sup('k−1')+' a'+sub('1')],
      ['Step 3: chord (1, 5)','α(a'+sub('1')+' + a'+sub('5')+') = 2α a'+sub('1')+' = 0','⇒ a'+sub('1')+' = … = a'+sub('n')+' = 0']
    ];
    const [h,l1,l2]=labels[stepIdx];
    g+=text(204,68,h,red,'','','text-anchor="start"');
    g+=text(204,96,l1,ink,'','','text-anchor="start"');
    g+=text(204,122,l2,blue,'','','text-anchor="start"');
    g+=text(204,152,'rank DΦ'+sub('A')+' = 2n (all n ≥ 6)',soft,'\\Phi_A','intro','text-anchor="start"');
    picture(196,g,'Directed graph of the Zariski full-rank witness X = C_n + alpha E_{1,5} showing three-step elimination');
    caption.innerHTML='Click through the three elimination steps on X = C<sub>n</sub> + α E<sub>1,5</sub> (α ≠ 0). All 2n tangent columns are linearly independent for every n ≥ 6.';
  }

  function paintDecoupling(idx){
    const ns=[4,6,8,10,12,14,16];
    const n=ns[idx];
    const blocks=[];
    let rem=n;
    while(rem>6||rem===4){blocks.push(4);rem-=4}
    if(rem===6)blocks.push(6);
    const N=n*(n-1), leaf=2*n, slice=N-leaf;
    const bx=35, by=22, size=144;
    let g=`<rect x="${bx}" y="${by}" width="${size}" height="${size}" fill="none" stroke="${rule}" stroke-width="1.4"/>`;
    let pos=0;
    blocks.forEach((b)=>{
      const x=bx+size*pos/n, y=by+size*pos/n, w=size*b/n;
      const col=(b===4)?blue:red;
      g+=`<rect x="${x}" y="${y}" width="${w}" height="${w}" fill="${col}" fill-opacity=".16" stroke="${col}" stroke-width="1.6"/>`;
      g+=text(x+w/2,y+w/2+4,'S'+sub(String(b))+sup('−1'),col,b===4?'S_4':'S_6','kam');
      pos+=b;
    });
    g+=text(bx+size/2,by+size+18,'A'+sub('0')+' = diag('+blocks.map(b=>'S'+sub(String(b))+sup('−1')).join(', ')+')',ink,'A','intro');
    // Right-hand dimension breakdown (n=4 is sharp exception: rank <= 7, uses 6-dim reduced level sets)
    g+=text(205,54,'n = '+n+' ('+blocks.join(' + ')+')',ink,'n','intro','text-anchor="start"');
    g+=text(205,82,'Ambient dim N = '+N,ink,'N','intro','text-anchor="start"');
    if(n===4){
      g+=text(205,108,'Leaf rank ≤ 7 (Remark 4.2)',blue,'\\Omega_A','intro','text-anchor="start"');
      g+=text(205,134,'Reduced 6-dim shells M'+sub('c'),red,'\\mathcal{M}_c','intro','text-anchor="start"');
    }else{
      g+=text(205,108,'Leaf dim 2n = '+leaf,blue,'\\Omega_A','intro','text-anchor="start"');
      g+=text(205,134,'Transverse slice = '+slice,red,'\\mathcal{W}','intro','text-anchor="start"');
    }
    g+=text(205,160,'sign det(D'+sup('2')+'H'+sub('0')+sup('BNF')+') = +',soft,'H_A','intro','text-anchor="start"');

    const dimRow=(n===4)
      ?`<tr><th>Ambient space V = ℝ<sup>12</sup></th><td>rank DΦ<sub>A</sub> ≤ 7 (reduced 6-dim shells M<sub>c</sub>)</td></tr>`
      :`<tr><th>Ambient space V = ℝ<sup>n(n−1)</sup></th><td>dim ${N} = ${leaf} (leaf) + ${slice} (slice)</td></tr>`;
    const tbl=`<table class="readout"><tr><th>Even dimension n = 2m</th><td>${n} = ${blocks.join(' + ')}</td></tr>`+
      dimRow+
      `<tr class="accent"><th>Kolmogorov Hessian det(D<sup>2</sup>H<sub>0</sub><sup>BNF</sup>)</th><td>strictly positive (${blocks.length} block${blocks.length>1?'s':''})</td></tr></table>`;
    picture(192,g,'Block-diagonal decoupling of A_0 into 4x4 and 6x6 blocks for even dimension n',tbl);
    caption.innerHTML=(n===4)
      ?'At n = 4, five bipartition-determinant ratios stay constant on each leaf wherever one determinant is nonzero (rank DΦ<sub>A</sub> ≤ 7); the n = 4 refutation uses the 6-dimensional reduced shells M<sub>c</sub>.'
      :'Every even n ≥ 6 decomposes into 4-DOF and at most one 6-DOF block with full rank 2n and strictly positive Kolmogorov Hessian determinant.';
  }

  function draw(){
    controls.replaceChildren();
    if(scene==='foliation')slider('Momentum scale <i>α</i>',0.5,2.0,0.05,v=>v.toFixed(2),paintFoliation);
    else if(scene==='spectrum')slider('Sphere angle <i>φ</i> (deg)',5,85,0.01,v=>v.toFixed(2)+'°',paintSpectrum);
    else if(scene==='zariski')choose(['1. (k−1, k+1)','2. (k, k+1)','3. chord (1, 5)'],paintZariski);
    else if(scene==='decoupling')choose(['n=4','n=6','n=8','n=10','n=12','n=14','n=16'],paintDecoupling);
  }

  function show(key,claim,node,renderMath){
    const step=profile.visuals[key];
    scene=step?.scene;
    if(!step)return;
    if(!scene)return showPlate($,element,step,node);
    state={foliation:1.0,spectrum:33.69,zariski:0,decoupling:2}[scene];
    const [title,heading,kind,intro,lesson,next]=lessons[scene];
    $('number').textContent=node.number;
    $('page').href=pdf(node.page);$('page').textContent='Paper · p. '+node.page+' ↗';
    $('guideTitle').textContent=title;$('figtitle').textContent=heading;$('kind').textContent=kind;
    for(const a of root.querySelectorAll('.chapters a:not(#indexLink)')){
      if(profile.visuals[a.hash.slice(1)]?.scene===scene)a.setAttribute('aria-current','page');
      else a.removeAttribute('aria-current');
    }
    $('plate').hidden=true;
    $('text').replaceChildren(element('h3',title),element('p',intro),element('p',lesson));
    if(next&&profile.visuals[next]){
      $('text').append(jump(next,lessons[profile.visuals[next].scene][1]+' →'));
    }
    renderMath?.($('text'));
    draw();
  }
  return {show,identify(fn){identify=fn;if(scene)mark()},save:()=>({scene,state}),restore(s){if(scene&&s?.scene===scene){state=s.state;draw()}}};
}
