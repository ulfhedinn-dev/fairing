use fairing_core::*; use fairing_core::flow::{pack,unpack};
type R=f32;
fn main(){
 let re:f64=std::env::args().nth(1).unwrap().parse().unwrap();
 let grid=Grid{nx:320,ny:160};
 let setup=Setup::at_reynolds(grid,24.0,re,0.1,Tunnel::Moving);
 let s=Shape::circle([110.3,79.5],12.0,160);
 let s2=Shape::ellipse([110.3,79.5],12.5,11.52,160);
 let mut f=Flow::<f64>::new(setup,&s).unwrap(); f.converge(1e-10,40000); let exact0=f.force()[0];
 let base=f.g.clone();
 f.set_shape(&s2).unwrap(); f.converge(1e-10,40000); let exact1=f.force()[0];
 let mut a=Adjoint::new(&f,[1.0,0.0]); a.converge(&f,1e-9,40000); let ga=a.gradient(&f);
 println!("Re={re} U={} nu={:.3} cd={:.5} {:.5} steps {} {}",setup.speed,setup.viscosity,f.coefficient(exact0,24.0),f.coefficient(exact1,24.0),f.steps,a.steps);
 for (batch,depth) in [(40,0),(40,8),(100,0),(100,5),(100,10),(200,5),(200,10),(400,5)] {
  let mut line=format!("batch {batch:3} depth {depth:2}: ");
  for warm in [false,true]{
   let mut f=Flow::<R>::new(setup,&s).unwrap();
   let ex=if warm{ for (d,s) in f.g.iter_mut().zip(&base){*d=R::of(*s);} f.set_shape(&s2).unwrap(); exact1}else{exact0};
   let mut acc=Anderson::new(depth.max(1)); let mut hit=[0;3];
   for k in 1..=(10000/batch){
    let b=pack(grid,&f.g); f.run(batch); let mut g=pack(grid,&f.g);
    let e=(f.force()[0]-ex).abs()/ex;
    for (i,t) in [1e-2,1e-3,1e-4].iter().enumerate(){ if e>*t {hit[i]=k*batch;} }
    if depth>0 {acc.improve(&b,&mut g); unpack(grid,&g,&mut f.g);}
   }
   line+=&format!(" {} {:?}",if warm{"warm"}else{"cold"},hit);
  }
  // adjoint cold
  let mut f=Flow::<R>::new(setup,&s2).unwrap(); f.converge(1e-7,30000);
  let mut a=Adjoint::new(&f,[1.0,0.0]); let mut acc=Anderson::new(depth.max(1)); let mut hit=[0;3];
  let nn:f64=ga.iter().map(|g|g[0]*g[0]+g[1]*g[1]).sum();
  for k in 1..=(10000/batch){
    let b=pack(grid,&a.nu); a.run(&f,batch); let mut g=pack(grid,&a.nu);
    let e=(a.gradient(&f).iter().zip(&ga).map(|(a,b)|(a[0]-b[0]).powi(2)+(a[1]-b[1]).powi(2)).sum::<f64>()/nn).sqrt();
    for (i,t) in [1e-1,1e-2,1e-3].iter().enumerate(){ if e>*t {hit[i]=k*batch;} }
    if depth>0 {acc.improve(&b,&mut g); unpack(grid,&g,&mut a.nu);}
  }
  println!("{line} adj {hit:?}");
 }
}
