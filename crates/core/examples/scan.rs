use fairing_core::*; use fairing_core::optimise::*;
fn main(){
 let grid=Grid{nx:200,ny:120}; let re=20.;
 let setup=Setup::at_reynolds(grid,24.0,re,0.1,Tunnel::Moving);
 let sq=std::env::args().nth(1).unwrap()=="square";
 let c=[70.3,59.6];
 let s=if sq {Shape::new(vec![[0.,0.],[1.,0.],[1.,1.],[0.,1.]]).scaled(452.4f64.sqrt()).resampled(200)}else{Shape::ellipse(c,16.0,9.0,200)};
 let k=s.centroid(); let s=s.moved([c[0]-k[0],c[1]-k[1]]);
 let tol=Tolerances{flow:1e-7,adjoint:1e-5,max_steps:60000,gain:1e-4};
 let mut z=Session::<f64>::new(setup,s,Constraint::Area,tol).unwrap(); z.optimise(1);
 println!("{:?} {} {}",z.phase,z.history[0].drag,z.shape.area());
 let d=Descent::new(&z.shape,Constraint::Area); let dir=d.direction(&z.shape,&z.gradient);
 let j0=z.history.last().unwrap().drag; println!("slope {}",dir.slope/j0);
 let mut f=Flow::<f64>::new(setup,&z.shape).unwrap();
 for st in [0.0,0.001,0.01,0.03,0.06,0.1,0.15,0.2,0.3,0.4,0.6,0.8,1.0,1.5]{
  let n=d.advance(&z.shape,&dir,st).unwrap(); f.set_shape(&n).unwrap(); f.converge(1e-10,30000);
  let j=f.coefficient(f.force()[0],24.0);
  println!("{st:6} dJ/J {:+.3e} pred {:+.3e} solid {} cuts {}",(j-j0)/j0,dir.slope/j0*st,f.solid().len(),f.cuts().len());
 }
 // rigid translation noise
 for t in 0..6 { let n=z.shape.moved([0.17*t as f64,0.0]); f.set_shape(&n).unwrap(); f.converge(1e-10,30000); println!("shift {:.2} cd {:.5}",0.17*t as f64,f.coefficient(f.force()[0],24.0)); }
}
