// Exact parity-split solver, for 1 <= maxN <= 64.
function paritySolver(maxN=64) {
 if (!Number.isInteger(maxN) || maxN < 1 || maxN > 64) throw Error('range: 1..64');
 const bsz=12,Z=1<<bsz,maxSub=new Uint8Array(Z),pc=new Uint8Array(Z),tri=[];
 for(let i=0;i<bsz;i++)for(let d=1;i+2*d<bsz;d++)tri.push((1<<i)|(1<<(i+d))|(1<<(i+2*d)));
 for(let m=1;m<Z;m++){
  pc[m]=pc[m>>1]+(m&1);let hit=0;
  for(const g of tri){if((m&g)===g){hit=g;break;}}
  if(!hit)maxSub[m]=pc[m];else{let v=0;for(;hit;hit&=hit-1)v=Math.max(v,maxSub[m^(hit&-hit)]);maxSub[m]=v;}
 }
 const table=[0],res=[],full=n=>2**n-1,chunks=a=>maxSub[a&4095]+maxSub[(a>>>12)&4095]+maxSub[a>>>24];
 const ix=b=>31-Math.clz32(b),lb=a=>a&-a;
 for(let N=1;N<=maxN;N++){
  const target=table.at(-1)+1,m=(N+1)>>1,k=N>>1,eFull=full(m),oFull=full(k);
  const makePairs=n=>Array.from({length:n},(_,x)=>Array.from({length:Math.min(x,n-1-x)},(_,i)=>[1<<(x-i-1),1<<(x+i+1)]));
  const ep=makePairs(m),op=makePairs(k);
  const evenBan=Array.from({length:m},(_,x)=>Array.from({length:x},(_,i)=>((i+x)%2)?1<<((i+x-1)>>1):0));
  const oddConf=Array.from({length:k},(_,x)=>Array.from({length:k},(_,i)=>((i+x)%2)?1<<((i+x+1)>>1):0));
  let en=0,on=0,wE=0,wO=0;
  function dfsO(a,o,c,E,need){
   on++;
   if(c>=need){wE=E;wO=o;return true;}
   if(!a||c+chunks(a)<need||c+(table[k-ix(lb(a))]??k)<need)return false;
   let b=lb(a),x=ix(b);a^=b;
   let ban=0;for(const [i,j] of op[x])if(o&i)ban|=j;
   for(let v=a;v;v&=v-1){const q=lb(v);if(E&oddConf[x][ix(q)])ban|=q;}
   return dfsO(a&~ban,o|b,c+1,E,need)||dfsO(a,o,c,E,need);
  }
  function dfsE(a,E,c,O){
   en++;
   if(c>=target){wE=E;wO=0;return true;}
   const upperO=Math.min(table[k]??k,chunks(O));
   if(c+upperO+Math.min(chunks(a),a?(table[m-ix(lb(a))]??m):0)<target)return false;
   if(!a)return dfsO(O,0,0,E,target-c);
   let b=lb(a),x=ix(b);a^=b;let ban=0,banO=0;
   for(const [i,j] of ep[x])if(E&i)ban|=j;
   for(let v=E;v;v&=v-1)banO|=evenBan[x][ix(lb(v))];
   return dfsE(a&~ban,E|b,c+1,O&~banO)||dfsE(a,E,c,O);
  }
  const yes=dfsE(eFull^1,1,1,oFull);table.push(yes?target:target-1);
  if(yes){let w=[];for(let i=0;i<N;i++)if(i%2?(wO&(1<<(i>>1))):(wE&(1<<(i>>1))))w.push(i);
    for(let i of w)for(let j of w)if(i<j&&w.includes(2*j-i))throw Error('witness invalid');
    if(w.length!==target)throw Error('wrong size');
  }
  res.push({N,value:table[N],en,on,yes});
 }
 return res;
}
const res=paritySolver(Number(process.argv[2]??64));
console.log(JSON.stringify(res));
