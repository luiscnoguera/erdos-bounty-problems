function best(q) {
  if (!(q%2) || q>31 || q<3) throw Error('odd q, 3..31');
  const M=Array.from({length:q},(_,x)=>Array.from({length:q},(_,z)=>((x+z)*((q+1)>>1))%q));
  const col=new Int8Array(q),queue=new Int8Array(q),ix=u=>31-Math.clz32(u&-u);
  let answer=1,nodes=0;
  function ok(s) {
    col.fill(0);
    for(let u=s;u;u&=u-1){const x=ix(u);if(col[x])continue;
      col[x]=1;queue[0]=x;let n=1;
      for(let i=0;i<n;i++)for(let v=s^(1<<queue[i]);v;v&=v-1){
        const a=queue[i],b=ix(v);if(!(s&(1<<M[a][b])))continue;
        if(!col[b]){col[b]=-col[a];queue[n++]=b;}else if(col[a]===col[b])return false;
      }
    }
    return true;
  }
  function rec(s,a,k){
    nodes++;
    if(k+q-a<=answer)return;
    for(let i=a;i<q;i++){
      const u=s|(1<<i);if(!ok(u))continue;
      answer=Math.max(answer,k+1);rec(u,i+1,k+1);
    }
  }
  rec(1,1,1);return {q,answer,nodes};
}
const want=[2,4,4,5,6,7,8,8,8,9,10,10,11];
for(let q=3;q<=27;q+=2){
  const ans=best(q);
  if(ans.answer!==want[(q-3)/2])throw Error("unexpected "+JSON.stringify(ans));
  console.log(ans);
}
