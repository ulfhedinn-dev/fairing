// Runs the solver off the main thread, a slice at a time, so that a new
// message is never more than a fraction of a second away from being heard.

import { Phase, type FromWorker, type ToWorker } from "./protocol";
import { Solver } from "./solver";

const FRAME_MS = 80;

const post = (m: FromWorker, transfer: Transferable[] = []): void => {
  self.postMessage(m, { transfer });
};

// Yields to the message queue without the minimum delay of setTimeout.
const channel = new MessageChannel();
const soon = (f: () => void): void => {
  channel.port1.onmessage = f;
  channel.port2.postMessage(0);
};

let run = 0;
let phase: Phase = Phase.Unsteady;
let started = false;
let reshaping = false;
let checking = false;
let looping = false;
let lastFrame = 0;
let bare: Float64Array = new Float64Array(0);
let accepted: Float64Array[] = [];
let count = 0;

function frame(solver: Solver): void {
  const outline = solver.outline();
  const field = solver.field();
  const influence = solver.influence();
  const history = solver.history();
  post({ type: "frame", run, phase, history, outline, accepted, field, influence }, [
    outline.buffer,
    field.buffer,
    influence.buffer,
  ]);
  accepted = [];
  lastFrame = performance.now();
}

function loop(solver: Solver): void {
  if (!started) {
    looping = false;
    return;
  }
  if (checking) {
    const progress = solver.tickCheck();
    if (progress >= 1) {
      checking = false;
      const [adjoint, difference] = solver.checkResult();
      post({ type: "checked", run, adjoint, difference });
    } else {
      post({ type: "checking", run, progress });
    }
  } else if (phase === Phase.Ready && reshaping) {
    phase = solver.improve();
  } else {
    phase = solver.tick();
    if (solver.count() > count) {
      // With a cover, a first wrapping is already on show by now.
      accepted.push(count === 0 ? bare : solver.outline());
      count = solver.count();
    }
  }
  const idle = !checking && (phase >= Phase.Optimal || (phase === Phase.Ready && !reshaping));
  if (idle || performance.now() - lastFrame > FRAME_MS) frame(solver);
  looping = !idle;
  if (looping) soon(() => loop(solver));
}

function wake(solver: Solver): void {
  if (!looping) {
    looping = true;
    soon(() => loop(solver));
  }
}

function receive(solver: Solver, data: ToWorker): void {
  switch (data.type) {
    case "start": {
      run = data.run;
      checking = false;
      reshaping = data.reshape;
      const refusal = solver.start(data.options);
      started = !refusal;
      if (refusal) {
        phase = Phase.Unsteady;
        post({ type: "refused", run, reason: refusal });
        return;
      }
      phase = Phase.Flow;
      bare = solver.outline();
      accepted = [];
      count = 0;
      break;
    }
    case "reshape":
      reshaping = data.on;
      break;
    case "check":
      checking = solver.startCheck(data.seed);
      break;
    case "load":
      return;
  }
  wake(solver);
}

self.onmessage = async ({ data }: MessageEvent<ToWorker>) => {
  if (data.type !== "load") return;
  try {
    const solver = await Solver.load(await (await fetch(data.url)).arrayBuffer());
    self.onmessage = (e: MessageEvent<ToWorker>) => receive(solver, e.data);
    post({ type: "ready" });
  } catch (e) {
    post({ type: "failed", message: String(e) });
  }
};
