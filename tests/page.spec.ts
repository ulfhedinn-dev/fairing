import { expect, test, type Page } from "@playwright/test";

const SOLVING = 120_000;

/** Opens the page and fails the test on any script error. */
async function open(page: Page): Promise<void> {
  const errors: string[] = [];
  page.on("pageerror", (e) => errors.push(e.message));
  page.on("console", (m) => m.type() === "error" && errors.push(m.text()));
  await page.goto("./");
  await expect(page.locator("#status")).toHaveText("Ready to reshape", { timeout: SOLVING });
  expect(errors).toEqual([]);
}

async function saving(page: Page): Promise<number> {
  const text = (await page.locator("#saving").textContent()) ?? "";
  return Number(text.replace("−", "-").replace("%", ""));
}

test("a circle reshapes itself into something with much less drag", async ({ page }) => {
  await open(page);
  await page.getByRole("button", { name: "Reshape" }).click();
  await expect(page.locator("#status")).toContainText("Done", { timeout: SOLVING });
  expect(await saving(page)).toBeLessThan(-30);

  await page.getByText("Table", { exact: true }).click();
  const rows = page.locator("#table tr");
  expect(await rows.count()).toBeGreaterThan(6);
  await expect(rows.last().locator("td").last()).toHaveText("100.0%");

  // Going over the chart brings back an earlier drag value.
  const first = (await rows.first().locator("td").nth(1).textContent()) ?? "";
  await page.locator("#chart").hover({ position: { x: 42, y: 60 } });
  await expect(page.locator("#tip")).toContainText(`Start: ${first}`);
});

test("a drawn shape is solved, and its gradient survives the check", async ({ page }) => {
  await open(page);
  await page.locator("#mirror").uncheck();
  await page.getByRole("radio", { name: "Draw one" }).click();
  await expect(page.locator("#hint")).toBeVisible();
  const box = (await page.locator("#tunnel").boundingBox())!;
  const at = (t: number): [number, number] => [
    box.x + 420 + 90 * Math.cos(t) + 18 * Math.cos(3 * t),
    box.y + 220 + 55 * Math.sin(t) + 35 * Math.cos(t),
  ];
  await page.mouse.move(...at(0));
  await page.mouse.down();
  // Overshoot, as a hand would. The page should trim the crossing ends.
  for (let k = 1; k <= 48; k++) await page.mouse.move(...at((k / 48) * 6.6));
  await page.mouse.up();
  await expect(page.locator("#status")).toHaveText("Ready to reshape", { timeout: SOLVING });

  await page.locator("#check").click();
  await expect(page.locator("#proof")).toBeVisible({ timeout: SOLVING });
  const gap = Number((await page.locator("#gap").textContent())?.replace("%", ""));
  expect(gap).toBeLessThan(0.1);
});

test("a cover starts worse and ends better than the bare shape", async ({ page }) => {
  await open(page);
  await page.getByRole("radio", { name: "Square" }).click();
  await page.getByText("The shape inside.").click();
  await page.getByRole("button", { name: "Reshape" }).click();
  await expect(page.locator("#status")).toContainText("Done", { timeout: SOLVING });
  expect(await saving(page)).toBeLessThan(-4);
  await expect(page.locator("#saving-note")).toHaveText("less drag than the bare shape");
});

test("pausing, starting over and changing the flow all take effect", async ({ page }) => {
  await open(page);
  await page.getByRole("button", { name: "Reshape" }).click();
  await expect(page.locator("#result")).toBeVisible({ timeout: SOLVING });
  await page.getByRole("button", { name: "Pause" }).click();
  await expect(page.locator("#status")).toContainText("Paused", { timeout: SOLVING });
  await page.getByRole("button", { name: "Start over" }).click();
  await expect(page.locator("#result")).toBeHidden();
  await page.locator("#reynolds").fill("100");
  await expect(page.locator("#reynolds-value")).toHaveText("100");
  await expect(page.locator("#mirror")).toBeDisabled();
  await expect(page.locator("#status")).toHaveText("Ready to reshape", { timeout: SOLVING });
});

test("it fits a phone", async ({ page }) => {
  await page.setViewportSize({ width: 360, height: 740 });
  await open(page);
  const wide = await page.evaluate(() => document.documentElement.scrollWidth);
  expect(wide).toBeLessThanOrEqual(360);
});
