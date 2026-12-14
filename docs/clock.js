function chronology(D,H,L,a,B,ref) {
  if (![D,H,L,a,B,ref].every(x=>Number.isFinite(x)&&x>0)) throw Error("Enter positive finite values");
  const post=H/L, required=B>L?D/(2*(B-L)):null;
  const answer={age:L*(1+D/(2*H*a)),post,ancestral:a*post,required,
    internal:required===null?null:required/post,external:required===null?null:required/ref};
  if(Object.values(answer).some(x=>x!==null&&!Number.isFinite(x))) throw Error("Values outside numeric range");
  return answer;
}
if(typeof module!=="undefined") module.exports=chronology;
